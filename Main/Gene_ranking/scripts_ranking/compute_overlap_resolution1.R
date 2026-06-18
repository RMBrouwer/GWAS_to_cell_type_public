suppressPackageStartupMessages(library("argparse"))
suppressPackageStartupMessages(library("utils"))
suppressPackageStartupMessages(library("stringr"))

# this script gathers all the data to investigates what happens with gene ranking if a) one of the cell types is removed from the dataset or b) if one of the clusters is subsetted
# run separately per method - no need to compare methods in this part of the analysis

# create parser object
parser = ArgumentParser()

# set seed for reproduction (random genes when they are tied)
set.seed(22042012)

# specify our desired options
# by default ArgumentParser will add an help option
parser$add_argument("--dataset_id_list", help ="list of the datasets to include in this comparison (same level)")
parser$add_argument("--main_id", help="main id used for naming of output file")
parser$add_argument("--level", nargs="+", help ="cell type level")
parser$add_argument("--method", help="method the ranking is based on, should be one of ['FUMA','EWCE','CELLECT','sclinker','EPIC']")
args = parser$parse_args()

# get arguments
ids = as.list(scan(text=args$dataset_id_list, what = "", sep = ","))
id_main = args$main_id
level = args$level
method = args$method

# all GWAS-to-cell-type rankings combine all cell types into one file
# read those files

if (method == "FUMA")
{
for (i in c(1:length(ids)))
{
id = ids[i]

FUMA = read.table(sprintf("FUMA_cell_typing/%s/%s/means_cell_log_counts_pM.tsv",id,level),header=T)
FUMA = FUMA[which(rowSums(FUMA[,-1]) > 0),]

for (ct in names(FUMA)[2:(dim(FUMA)[2]-1)])
{
FUMA[,sprintf("included_genes_%s_ID_%s",ct,id)] = NA
FUMA[which(FUMA[,ct] > 0),sprintf("included_genes_%s_ID_%s",ct,id)] = FUMA[which(FUMA[,ct] > 0),ct]
temp_metric = resid(lm(FUMA[,sprintf("included_genes_%s_ID_%s",ct,id)] ~ FUMA[,"Average"],na.action=na.exclude))
temp_rank = rank(resid(lm(FUMA[,sprintf("included_genes_%s_ID_%s",ct,id)] ~ FUMA[,"Average"],na.action=na.exclude)),na.last="keep",ties.method="random")
FUMA[,sprintf("FUMA_rank_%s_ID_%s",ct,id)] = max(temp_rank,na.rm=T) + 1 - temp_rank
FUMA[,sprintf("FUMA_metric_%s_ID_%s",ct,id)] = temp_metric
}

print(names(FUMA))

if (i == 1)
{
data_merge_method = FUMA[,c(grep("GENE",names(FUMA),value=T),grep("rank",grep("ID",names(FUMA),value=T),value=T))] 
data_merge_metric = FUMA[,c(grep("GENE",names(FUMA),value=T),grep("metric",grep("ID",names(FUMA),value=T),value=T))]
}
if (i > 1)
{
data_merge_method = merge(data_merge_method,FUMA[,c(grep("GENE",names(FUMA),value=T),grep("rank",grep("ID",names(FUMA),value=T),value=T))],by=c(1),all=T)
data_merge_metric = merge(data_merge_metric,FUMA[,c(grep("GENE",names(FUMA),value=T),grep("metric",grep("ID",names(FUMA),value=T),value=T))],by=c(1),all=T)
}
}
}
if (method == "EWCE")
{

for (i in c(1:length(ids)))
{
id = ids[i]

EWCE = read.table(sprintf("ewce/%s/%s/%s.%s_spec_ewce_linear.tsv",id,level,id,level),header=T)
colnames(EWCE) <- gsub("\\.", "_", colnames(EWCE))
EWCE = EWCE[which(rowSums(EWCE[,-1]) > 0),]
for (ct in names(EWCE)[2:(dim(EWCE)[2])])
{
EWCE[,sprintf("included_spec_%s_ID_%s",ct,id)] = NA
EWCE[which(EWCE[,ct] > 0),sprintf("included_spec_%s_ID_%s",ct,id)] = EWCE[which(EWCE[,ct] > 0),ct]
EWCE[,sprintf("EWCE_metric_%s_ID_%s",ct,id)] = EWCE[,sprintf("included_spec_%s_ID_%s",ct,id)]
temp_rank = rank(EWCE[,sprintf("included_spec_%s_ID_%s",ct,id)],na.last="keep",ties.method="random")
EWCE[,sprintf("EWCE_rank_%s_ID_%s",ct,id)] = max(temp_rank,na.rm=T) + 1 - temp_rank
}

if (i == 1)
{
data_merge_method = EWCE[,c(grep("GENE",names(EWCE),value=T),grep("rank",grep("ID",names(EWCE),value=T),value=T))]
data_merge_metric = EWCE[,c(grep("GENE",names(EWCE),value=T),grep("metric",grep("ID",names(EWCE),value=T),value=T))]
}
if (i > 1)
{
data_merge_method = merge(data_merge_method,EWCE[,c(grep("GENE",names(EWCE),value=T),grep("rank",grep("ID",names(EWCE),value=T),value=T))],by=c(1),all=T)
data_merge_metric = merge(data_merge_metric,EWCE[,c(grep("GENE",names(EWCE),value=T),grep("metric",grep("ID",names(EWCE),value=T),value=T))],by=c(1),all=T)
}
}
}

if (method == "CELLECT")
{
for (i in c(1:length(ids)))
{
id = ids[i]

CELLECT = read.table(gzfile(sprintf("cellex/%s/%s/%s.%s.esmu.csv.gz",id,level,id,level)),header=T,sep=",")
colnames(CELLECT) <- gsub("\\.", "_", colnames(CELLECT))
CELLECT = CELLECT[which(rowSums(CELLECT[,-1]) > 0),] 

for (ct in names(CELLECT)[2:(dim(CELLECT)[2])])
{
CELLECT[,sprintf("included_spec_%s_ID_%s",ct,id)] = NA
CELLECT[which(CELLECT[,ct] > 0), sprintf("included_spec_%s_ID_%s",ct,id)] = CELLECT[which(CELLECT[,ct]>0),ct]
CELLECT[,sprintf("CELLECT_metric_%s_ID_%s",ct,id)] = CELLECT[,sprintf("included_spec_%s_ID_%s",ct,id)]
temp_rank = rank(CELLECT[,sprintf("included_spec_%s_ID_%s",ct,id)],na.last="keep",ties.method="random")
CELLECT[,sprintf("CELLECT_rank_%s_ID_%s",ct,id)] = max(temp_rank,na.rm=T) + 1 - temp_rank
}

if (i == 1)
{
data_merge_method = CELLECT[,c(grep("gene",names(CELLECT),value=T),grep("rank",grep("ID",names(CELLECT),value=T),value=T))]
data_merge_metric = CELLECT[,c(grep("gene",names(CELLECT),value=T),grep("metric",grep("ID",names(CELLECT),value=T),value=T))]
}
if (i > 1)
{
data_merge_method = merge(data_merge_method,CELLECT[,c(grep("gene",names(CELLECT),value=T),grep("rank",grep("ID",names(CELLECT),value=T),value=T))],by=c(1),all=T)
data_merge_metric = merge(data_merge_metric,CELLECT[,c(grep("gene",names(CELLECT),value=T),grep("metric",grep("ID",names(CELLECT),value=T),value=T))],by=c(1),all=T)
}
}
}

if (method == "sclinker")
{
for (i in c(1:length(ids)))
{
id = ids[i]

sclinker = read.table(sprintf("sclinker/%s/%s/%s.%s_genescores.csv",id,level,id,level),header=T,sep=",")
colnames(sclinker) <- gsub("\\.", "_", colnames(sclinker))
colnames(sclinker)[1] = "GENE"
sclinker = sclinker[which(rowSums(sclinker[,-1]) > 0),]
sclinker = sclinker[which(rowSums(sclinker[,-1]) > 0),]
for (ct in names(sclinker)[2:(dim(sclinker)[2])])
{
sclinker[,sprintf("included_logfold_%s_ID_%s",ct,id)] = NA
sclinker[which(sclinker[,ct] > 0),sprintf("included_logfold_%s_ID_%s",ct,id)] = sclinker[which(sclinker[,ct] > 0),ct]
sclinker[,sprintf("sclinker_metric_%s_ID_%s",ct,id)] = sclinker[,sprintf("included_logfold_%s_ID_%s",ct,id)]
temp_rank = rank(sclinker[,sprintf("included_logfold_%s_ID_%s",ct,id)],na.last="keep",ties.method="random")
sclinker[,sprintf("sclinker_rank_%s_ID_%s",ct,id)] = max(temp_rank,na.rm=T) + 1 - temp_rank
}
if (i == 1)
{
data_merge_method = sclinker[,c(grep("GENE",names(sclinker),value=T),grep("rank",grep("ID",names(sclinker),value=T),value=T))]
data_merge_metric = sclinker[,c(grep("GENE",names(sclinker),value=T),grep("metric",grep("ID",names(sclinker),value=T),value=T))]
}
if (i > 1)
{
data_merge_method = merge(data_merge_method,sclinker[,c(grep("GENE",names(sclinker),value=T),grep("rank",grep("ID",names(sclinker),value=T),value=T))],by=c(1),all=T)
data_merge_metric = merge(data_merge_metric,sclinker[,c(grep("GENE",names(sclinker),value=T),grep("metric",grep("ID",names(sclinker),value=T),value=T))],by=c(1),all=T)
}
}
}

if (method == "EPIC")
{
for (i in c(1:length(ids)))
{
id = ids[i]

EPIC = read.table(sprintf("epic/%s/%s/%s.%s_rpkm.csv",id,level,id,level),header=T,sep=",")
colnames(EPIC) <- gsub("\\.", "_", colnames(EPIC))
colnames(EPIC)[1] = "GENE"
EPIC = EPIC[which(rowSums(EPIC[,-1]) > 0),]

for (ct in names(EPIC)[2:(dim(EPIC)[2]-1)])
{ 
EPIC[,sprintf("included_genes_%s_ID_%s",ct,id)] = NA
EPIC[which(EPIC[,ct] > 0),sprintf("included_genes_%s_ID_%s",ct,id)] = EPIC[which(EPIC[,ct] > 0),ct]
EPIC[,sprintf("EPIC_metric_%s_ID_%s",ct,id)] = EPIC[,sprintf("included_genes_%s_ID_%s",ct,id)]
temp_rank = rank(resid(lm(EPIC[,sprintf("included_genes_%s_ID_%s",ct,id)] ~ EPIC[,"Average"],na.action=na.exclude)),na.last="keep",ties.method="random")			      
EPIC[,sprintf("EPIC_rank_%s_ID_%s",ct,id)] = max(temp_rank,na.rm=T) + 1 - temp_rank
}

if (i == 1)
{
data_merge_method = EPIC[,c(grep("GENE",names(EPIC),value=T),grep("rank",grep("ID",names(EPIC),value=T),value=T))]
data_merge_metric = EPIC[,c(grep("GENE",names(EPIC),value=T),grep("metric",grep("ID",names(EPIC),value=T),value=T))]
}
if (i > 1)
{
data_merge_method = merge(data_merge_method,EPIC[,c(grep("GENE",names(EPIC),value=T),grep("rank",grep("ID",names(EPIC),value=T),value=T))],by=c(1),all=T)
data_merge_metric = merge(data_merge_metric,EPIC[,c(grep("GENE",names(EPIC),value=T),grep("metric",grep("ID",names(EPIC),value=T),value=T))],by=c(1),all=T)
}
}
}

if (method == "Cepo")
{
for (i in c(1:length(ids)))
{
id = ids[i]

Cepo = read.table(sprintf("cepo/%s/%s/%s.%s_cepo_filtered.tsv",id,level,id,level),header=T,sep="\t")
colnames(Cepo) <- gsub("\\.", "_", colnames(Cepo))
colnames(Cepo)[1] = "GENE"
Cepo = Cepo[which(rowSums(is.na(Cepo[,-1]))!=ncol(Cepo[,-1])),]

for (ct in names(Cepo)[2:(dim(Cepo)[2])])
{
Cepo[,sprintf("included_genes_%s_ID_%s",ct,id)] = NA
Cepo[which(is.finite(Cepo[,ct])),sprintf("included_genes_%s_ID_%s",ct,id)] = Cepo[which(is.finite(Cepo[,ct])),ct]
Cepo[,sprintf("Cepo_metric_%s_ID_%s",ct,id)] = Cepo[,sprintf("included_genes_%s_ID_%s",ct,id)]
temp_rank = rank(Cepo[,sprintf("included_genes_%s_ID_%s",ct,id)],na.last="keep",ties.method="random")
Cepo[,sprintf("Cepo_rank_%s_ID_%s",ct,id)] = max(temp_rank,na.rm=T) + 1 - temp_rank
}

if (i == 1)
{
data_merge_method = Cepo[,c(grep("GENE",names(Cepo),value=T),grep("rank",grep("ID",names(Cepo),value=T),value=T))]
data_merge_metric = Cepo[,c(grep("GENE",names(Cepo),value=T),grep("metric",grep("ID",names(Cepo),value=T),value=T))]
}
if (i > 1)
{
data_merge_method = merge(data_merge_method,Cepo[,c(grep("GENE",names(Cepo),value=T),grep("rank",grep("ID",names(Cepo),value=T),value=T))],by=c(1),all=T)
data_merge_metric = merge(data_merge_metric,Cepo[,c(grep("GENE",names(Cepo),value=T),grep("metric",grep("ID",names(Cepo),value=T),value=T))],by=c(1),all=T)
}
}
}

write.table(data_merge_metric,file=sprintf("combined_output/%s_multilevel1_%s_ct_metrics.csv",id_main,method),sep=",",row.names=F,col.names=T,quote=F)
save(data_merge_method,file=sprintf("combined_output/%s_multilevel1_%s_ct_ranks.rda", id_main, method))
