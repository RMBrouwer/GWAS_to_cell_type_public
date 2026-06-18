# script to read (FUMA cell type) prepared files, containing log2(CPM) means per cell type
# this script renames the ENSG identifiers into symbols. 
# Rachel Brouwer 12-07-23

library("rjson")
library("MASS")

cmdargs=commandArgs(trailingOnly=T)
dataset_id=cmdargs[1]
level=cmdargs[2]
configfile=cmdargs[3]

# set the paths to the directories from the config file
config=fromJSON(file = configfile)
conversion_file=config$conversion
scRNA_input_dir=config$scRNA_input_dir
outputdirtemp=sprintf("%s/processed_scRNA/",config$tempdir)
outputdir=sprintf("%s/processed_scRNA/",config$scGWAS_data)
system(sprintf("mkdir -p %s",outputdir))
system(sprintf("mkdir -p %s/boxcox",outputdir))
system(sprintf("mkdir -p %s",outputdirtemp))

data <- read.table(sprintf("%s/processed_scRNA/%s/%s/means_cell_log_counts_pM_scGWAS.tsv",config$scGWAS_data,dataset_id,level), header=T)
print(colnames(data))
# get a list of cell types (remove first column (genes) and last column (average))
cts = colnames(data)[2:(dim(data)[2]-1)]

gene_info = read.delim(conversion_file, sep="\t", header = T)

cat("All scRNA genes: ", nrow(data), "\n", sep="")
# 11-07-23 Rachel Brouwer: changed to match the structure of our conversion file 
match(data[,"GENE"], gene_info[,19]) -> ii
data[,"gene"] = gene_info[ii, "Approved.symbol"]
data = data[!is.na(data$gene), ]

cat("scRNA genes, after match gene_info: ", nrow(data), "\n", sep="")

# filter out all the genes that have no expression in this dataset

data = data[data$Average != 0,]

cat("scRNA genes, after removing genes that are not expressed at all: ", nrow(data), "\n", sep="")

data_subset = data[,c("gene",cts)]


write.table(data_subset, file=paste( outputdir, "/" , dataset_id, "/" , dataset_id, ".", level, ".avg", sep =""), row.names=F, col.names=T, quote=F, sep="\t")

# Rachel Brouwer 13/07/23
# The following part is completely missing from the example on Github, but following the paper and the example config file, we need a box-cox transformation on the scRNA values too. 
# We make the strong assumption here that the box-cox transformation is applied per cell type separately. 

boxcox_output = data.frame(data_subset[,"gene"])
names(boxcox_output) = c("gene")
for (ct in cts)
{
	
pdf(sprintf("%s/scRNA_hist_%s_%s_%s.pdf",outputdirtemp,dataset_id,level,ct))
expr = data_subset[,ct]
hist(expr, main="Raw -log2(CPM+1)")  ###

### Box-Cox transformation using log2(expr) - only on the positive expression values - so we add a small value

expr = expr + 0.01

Box = boxcox(expr ~ 1, lambda=seq(-2,2,0.05))
Cox = data.frame(Box$x, Box$y)
Cox2 = Cox[with(Cox, order(-Cox$Box.y)),]
	
lambda = Cox2[1, "Box.x"]
if(lambda == 0){
	lambda = Cox2[2, "Box.x"]
}
title(main=paste("lambda = ", lambda, sep=""))
zb0 = (expr ^ lambda - 1)/lambda
	
shift.factor = abs(median(expr)-median(zb0))
zb = zb0 + shift.factor

# 11-07-23 Rachel Brouwer: edited to use trait rather than non-existent gwasfile
hist(expr,  main=sprintf("%s.%s_expr_ct_%s",dataset_id,level,ct)  )
qqnorm(expr,  main=sprintf("%s.%s_expr_ct_%s",dataset_id,level,ct), pch=20); qqline(expr, col="red")
hist(zb, main=sprintf("%s.%s_expr_ct_%s_transformed",dataset_id,level,ct)  )
qqnorm(zb, main=sprintf("%s.%s_expr_ct_%s_transformed",dataset_id,level,ct), pch=20); qqline(zb, col="red")

dev.off()

boxcox_output[,ct] = zb
}
write.table(boxcox_output, file=paste( outputdir, "/boxcox/" , dataset_id, ".", level, ".avg_boxcox.txt", sep =""), row.names=F, col.names=T, quote=F, sep="\t")




