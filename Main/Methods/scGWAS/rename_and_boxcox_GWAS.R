### Box-Cox transformation of Magma results
# Original script: 1.run_boxcox.R from https://github.com/bsml320/scGWAS/tree/main/analysis
# 11-07-23 Rachel Brouwer: add config file to read the relevant parameters
library("rjson")
# 12-07-23 Rachel Brouwer: added library MASS 
library("MASS")

cmdargs=commandArgs(trailingOnly=T)
trait=cmdargs[1]
configfile=cmdargs[2]

# set the paths to the directories from the config file
config=fromJSON(file = configfile)
conversion_file=config$conversion
magma_dir=config$magmadir
outputdirtemp=sprintf("%s/processed_GWAS/boxcox/",config$tempdir)
outputdir=sprintf("%s/processed_GWAS/boxcox/",config$scGWAS_data)


system(sprintf("mkdir -p %s", outputdir))
system(sprintf("mkdir -p %s", outputdirtemp))

### gene_info file, which can be downloaded from NCBI, includes mapping information between gene ID and symbol
# 11-07-23 Rachel Brouwer: use different gene conversion file to map our ENSG gene names to symbol
# gene_info = read.delim("Homo_sapiens.gene_info", as.is=T)

gene_info = read.delim(conversion_file, sep="\t", header = T)

###
par(mfrow=c(3,2))
# 11-07-23 Rachel Brouwer: added code to write figures to disk rather than to screen
pdf(sprintf("%s/Magma_gene_hist_%s.pdf",outputdirtemp,trait))

# 11-07-23 Rachel Brouwer: changed to match our directory structure and be flexible in the trait
gwas_magma = read.table(sprintf("%s/all_ensemble/%s_all_ensemble_magma.genes.out",magma_dir,trait), as.is=T, header=T)

# 11-07-23 Rachel Brouwer: removed, there is not gwasfile[k] in our analysis.
# output = strsplit(gwasfile[k], split="\\.")[[1]][1]
	
cat("Raw gwas genes: ", nrow(gwas_magma), "\n", sep="")
# 11-07-23 Rachel Brouwer: changed to match the structure of our conversion file 
match(gwas_magma[,1], gene_info[,19]) -> ii
gwas_magma$Symbol = gene_info[ii, "Approved.symbol"]
gwas_magma = gwas_magma[!is.na(gwas_magma$Symbol), ]

cat("GWAS genes, after match gene_info: ", nrow(gwas_magma), "\n", sep="")

# 12-07-23 Rachel Brouwer: our magma output does not contain "P" as in original script since we ran the multi option - replace here.
p = -log10(gwas_magma[,"P_MULTI"])
hist(p, main="Raw -log10(P)")  ###

### Box-Cox transformation using -log10(p)
Box = boxcox(p ~ 1, lambda=seq(-2,2,0.05))
Cox = data.frame(Box$x, Box$y)
Cox2 = Cox[with(Cox, order(-Cox$Box.y)),]
	
lambda = Cox2[1, "Box.x"]
if(lambda == 0){
	lambda = Cox2[2, "Box.x"]
}
title(main=paste("lambda = ", lambda, sep=""))
zb = (p ^ lambda - 1)/lambda
names(zb) = gwas_magma[,"Symbol"]
	
shift.factor = abs(median(p)-median(zb))
zb = zb + shift.factor

# 11-07-23 Rachel Brouwer: edited to use trait rather than non-existent gwasfile
hist(p,  main=gsub(".genes.out","",trait)  )
qqnorm(p,  main=gsub(".genes.out","",trait), pch=20); qqline(p, col="red")
hist(zb, main=gsub(".genes.out","",trait)  )
qqnorm(zb, main=gsub(".genes.out","",trait), pch=20); qqline(zb, col="red")

dev.off()

write.table(cbind(names(zb), zb), file=paste( outputdir, "/",trait, ".magma_boxcox.txt", sep=""), row.names=F, col.names=F, quote=F, sep="\t")


