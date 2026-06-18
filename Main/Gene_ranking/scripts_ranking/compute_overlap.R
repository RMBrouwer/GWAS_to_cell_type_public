suppressPackageStartupMessages(library("argparse"))
suppressPackageStartupMessages(library("utils"))
suppressPackageStartupMessages(library("stringr"))

# create parser object
parser = ArgumentParser()

# set seed for reproduction (random genes when they are tied)
set.seed(22042011)

# specify our desired options
# by default ArgumentParser will add an help option
parser$add_argument("--dataset_id", help ="name of the dataset")
parser$add_argument("--level", help="Cell type level, e.g. 'level_1' (assuming the cell types are labeled 'cell_type_level_1' etc in the dataset")
args = parser$parse_args()

# get arguments
id = args$dataset_id
level = args$level

# we will create a data object that contains the ranking per gene per cell type
ct_data = list()
ct_data_metrics = list() 

# all cell types that passed QC:
#my_files <- list.files(pattern= "csv$", path=sprintf("case-control_DEG/results_DGE_DESeq2/%s/%s/",id,level))
#cts = matrix(unlist(mapply(str_split,my_files,pattern="\\.")),nrow=3)[2,]

temp = read.table((sprintf("cellex/%s/%s/%s.%s.esmu_fmt.csv",id,level,id,level)),sep=",",header=T)
cts = names(temp)[2:dim(temp)[2]]

# all GWAS-to-cell-type rankings combine all cell types into one file
# read those files

FUMA = read.table(sprintf("FUMA_cell_typing/%s/%s/means_cell_log_counts_pM.tsv",id,level),header=T)
EWCE = read.table(sprintf("ewce/%s/%s/%s.%s_spec_ewce_linear.tsv",id,level,id,level),header=T)
CELLECT = read.table(gzfile(sprintf("cellex/%s/%s/%s.%s.esmu.csv.gz",id,level,id,level)),header=T,sep=",")
sclinker = read.table(sprintf("sclinker/%s/%s/%s.%s_genescores.csv",id,level,id,level),header=T,sep=",")
EPIC = read.table(sprintf("epic/%s/%s/%s.%s_rpkm.csv",id,level,id,level),header=T,sep=",")
Cepo = read.table(sprintf("cepo/%s/%s/%s.%s_cepo_filtered.tsv",id,level,id,level),header=T,sep="\t")

# Fix the naming of the cell types that contained slashes originally - here replaced by "."
colnames(EWCE) <- gsub("\\.", "_", colnames(EWCE))
colnames(CELLECT) <- gsub("\\.", "_", colnames(CELLECT))
colnames(sclinker) <- gsub("\\.", "_", colnames(sclinker))
colnames(EPIC) <- gsub("\\.", "_", colnames(EPIC))
colnames(Cepo) <- gsub("\\.", "_", colnames(Cepo))

# these files contain a different number of genes (different filtering)
 
# Filter genes that are zero for each cell type
FUMA = FUMA[which(rowSums(FUMA[,-1]) > 0),]
EWCE = EWCE[which(rowSums(EWCE[,-1]) > 0),]
CELLECT = CELLECT[which(rowSums(CELLECT[,-1]) > 0),] # none removed
sclinker = sclinker[which(rowSums(sclinker[,-1]) > 0),]
EPIC = EPIC[which(rowSums(EPIC[,-1]) > 0),] # none removed
# slightly different filtering for Cepo - here lowly expressed genes are replaced by NA
Cepo = Cepo[which(rowSums(is.na(Cepo[,-1]))!=ncol(Cepo[,-1])),]

# New number of gene counts

for (ct in cts)
{

FUMA[,sprintf("included_genes_%s",ct)] = NA
FUMA[which(FUMA[,ct] > 0),sprintf("included_genes_%s",ct)] = FUMA[which(FUMA[,ct] > 0),ct]
temp_metric = resid(lm(FUMA[,sprintf("included_genes_%s",ct)] ~ FUMA[,"Average"],na.action=na.exclude))
temp_rank = rank(temp_metric,na.last="keep",ties.method="random")
FUMA[,sprintf("FUMA_rank_%s",ct)] = max(temp_rank,na.rm=T) + 1 - temp_rank
FUMA[,sprintf("FUMA_metric_%s",ct)] = temp_metric

EWCE[,sprintf("included_spec_%s",ct)] = NA
EWCE[which(EWCE[,ct] > 0),sprintf("included_spec_%s",ct)] = EWCE[which(EWCE[,ct] > 0),ct]
EWCE[,sprintf("EWCE_metric_%s",ct)] = EWCE[,sprintf("included_spec_%s",ct)]
temp_rank = rank(EWCE[,sprintf("included_spec_%s",ct)],na.last="keep",ties.method="random")
EWCE[,sprintf("EWCE_rank_%s",ct)] = max(temp_rank,na.rm=T) + 1 - temp_rank

CELLECT[,sprintf("included_spec_%s",ct)] = NA
CELLECT[which(CELLECT[,ct] > 0), sprintf("included_spec_%s",ct)] = CELLECT[which(CELLECT[,ct]>0),ct]
CELLECT[,sprintf("CELLECT_metric_%s",ct)] = CELLECT[,sprintf("included_spec_%s",ct)]
temp_rank = rank(CELLECT[,sprintf("included_spec_%s",ct)],na.last="keep",ties.method="random")
CELLECT[,sprintf("CELLECT_rank_%s",ct)] = max(temp_rank,na.rm=T) + 1 - temp_rank

sclinker[,sprintf("included_logfold_%s",ct)] = NA
sclinker[which(sclinker[,ct] > 0),sprintf("included_logfold_%s",ct)] = sclinker[which(sclinker[,ct] > 0),ct]
temp_rank = rank(sclinker[,sprintf("included_logfold_%s",ct)],na.last="keep",ties.method="random")
sclinker[,sprintf("sclinker_metric_%s",ct)] = sclinker[,sprintf("included_logfold_%s",ct)]
sclinker[,sprintf("sclinker_rank_%s",ct)] = max(temp_rank,na.rm=T) + 1 - temp_rank

EPIC[,sprintf("included_genes_%s",ct)] = NA
EPIC[which(EPIC[,ct] > 0),sprintf("included_genes_%s",ct)] = EPIC[which(EPIC[,ct] > 0),ct]
temp_metric = resid(lm(EPIC[,sprintf("included_genes_%s",ct)] ~ EPIC[,"Average"],na.action=na.exclude))
temp_rank = rank(temp_metric,na.last="keep",ties.method="random")
EPIC[,sprintf("EPIC_rank_%s",ct)] = max(temp_rank,na.rm=T) + 1 - temp_rank
EPIC[,sprintf("EPIC_metric_%s",ct)] = temp_metric 
	
# Cepo excludes cell types that have less than 20 cells 
if (ct %in% colnames(Cepo))
{
Cepo[,sprintf("included_genes_%s",ct)] = NA
Cepo[which(is.finite(Cepo[,ct])),sprintf("included_genes_%s",ct)] = Cepo[which(is.finite(Cepo[,ct])),ct]
temp_rank = rank(Cepo[,sprintf("included_genes_%s",ct)],na.last="keep",ties.method="random")
Cepo[,sprintf("Cepo_rank_%s",ct)] = max(temp_rank,na.rm=T) + 1 - temp_rank
Cepo[,sprintf("Cepo_metric_%s",ct)] = Cepo[,sprintf("included_genes_%s",ct)]
}
if (!(ct %in% colnames(Cepo)))
{
Cepo[,sprintf("Cepo_rank_%s",ct)] = NA
Cepo[,sprintf("Cepo_metric_%s",ct)] = NA
}

data_merge_ct_ranks = FUMA[,c("GENE",sprintf("FUMA_rank_%s",ct))]
colnames(data_merge_ct_ranks) = c("GENE",sprintf("FUMA_rank_%s",ct))
data_merge_ct_ranks = merge(data_merge_ct_ranks,EWCE[,c(colnames(EWCE)[1],sprintf("EWCE_rank_%s",ct))], by=c(1), all=T)
data_merge_ct_ranks = merge(data_merge_ct_ranks,CELLECT[,c(colnames(CELLECT)[1],sprintf("CELLECT_rank_%s",ct))], by=c(1), all=T)
data_merge_ct_ranks = merge(data_merge_ct_ranks,sclinker[,c(colnames(sclinker)[1],sprintf("sclinker_rank_%s",ct))], by=c(1), all=T)
data_merge_ct_ranks = merge(data_merge_ct_ranks,EPIC[,c(colnames(EPIC)[1],sprintf("EPIC_rank_%s",ct))], by=c(1), all=T)
data_merge_ct_ranks = merge(data_merge_ct_ranks,Cepo[,c(colnames(Cepo)[1],sprintf("Cepo_rank_%s",ct))], by=c(1), all=T)

ct_data[[ct]] = data_merge_ct_ranks

data_merge_ct_metrics = FUMA[,c("GENE",sprintf("FUMA_metric_%s",ct))]
colnames(data_merge_ct_metrics) = c("GENE",sprintf("FUMA_metric_%s",ct))
data_merge_ct_metrics = merge(data_merge_ct_metrics,EWCE[,c(colnames(EWCE)[1],sprintf("EWCE_metric_%s",ct))], by=c(1), all=T)
data_merge_ct_metrics = merge(data_merge_ct_metrics,CELLECT[,c(colnames(CELLECT)[1],sprintf("CELLECT_metric_%s",ct))], by=c(1), all=T)
data_merge_ct_metrics = merge(data_merge_ct_metrics,sclinker[,c(colnames(sclinker)[1],sprintf("sclinker_metric_%s",ct))], by=c(1), all=T)
data_merge_ct_metrics = merge(data_merge_ct_metrics,EPIC[,c(colnames(EPIC)[1],sprintf("EPIC_metric_%s",ct))], by=c(1), all=T)
data_merge_ct_metrics = merge(data_merge_ct_metrics,Cepo[,c(colnames(Cepo)[1],sprintf("Cepo_metric_%s",ct))], by=c(1), all=T)

ct_data_metrics[[ct]] = data_merge_ct_metrics
}

save(ct_data,file=sprintf("combined_output/%s_%s_ct_ranks.rda", id,level))

outcsv = ct_data_metrics[[1]]
for (j in c(2:length(ct_data_metrics)))
outcsv = merge(outcsv,ct_data_metrics[[j]],by="GENE")

write.table(outcsv,sprintf("combined_output/all_metrics_%s_%s.csv",id,level), col.names=T,row.names=F,quote=F,sep=',')
