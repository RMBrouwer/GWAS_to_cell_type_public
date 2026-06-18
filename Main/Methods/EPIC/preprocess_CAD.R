library(stringr)

cmdargs=commandArgs(trailingOnly=T)
infile="GCST90132314_buildGRCh37.tsv"
trait=cmdargs[1]
input_GWAS_dir=cmdargs[2]
reformatted_dir=cmdargs[3]
ref_dir=cmdargs[4]

data=read.table(sprintf("%s/%s",input_GWAS_dir,infile),header=T)
data_ref=read.table(sprintf("%s/g1000_eur.bim",ref_dir),header=F)
names(data_ref) <- c("chromosome","rsid","None","base_pair_location","a1","a2")    

fdata <- merge(data,data_ref,by=c("chromosome","base_pair_location"),all.x=F,all.y=F)

colnames(fdata)[which(colnames(fdata)== "p_value")] = "P"
colnames(fdata)[which(colnames(fdata)== "standard_error")] = "se"

keep <- which((toupper(as.character(fdata$effect_allele)) == as.character(fdata$a1) & toupper(as.character(fdata$other_allele)) == as.character(fdata$a2)) | (toupper(as.character(fdata$effect_allele)) == as.character(fdata$a2) & toupper(as.character(fdata$other_allele)) == as.character(fdata$a1)))

fdata[, "MAF"] = pmin(fdata[, "effect_allele_frequency"], 1-fdata[, "effect_allele_frequency"])

fdata[,"A1"] = toupper(fdata[,"effect_allele"])
fdata[,"A2"] = toupper(fdata[,"other_allele"])
colnames(fdata)[which(colnames(fdata)== "base_pair_location")] = "pos"
colnames(fdata)[which(colnames(fdata)== "chromosome")] = "chr"
colnames(fdata)[which(colnames(fdata)== "n")] = "N"

write.table(fdata[,c("chr","pos","rsid","A1","A2","beta","se","P","MAF","N")],sprintf("%s/%s_reformatted",reformatted_dir,trait),row.names=F,quote=F,col.names=T)
