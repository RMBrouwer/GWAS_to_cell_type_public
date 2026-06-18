## Processing of brainSCOPE data; reading the files in sparse format, adding metadata
## Data downloaded from https://brainscope.gersteinlab.org/output-sample-annotated-matrix.html; meta data downloaded from https://brainscope.gersteinlab.org/key_resource_files.html on 16/07/2024
## Goal of this analysis is 1) to replicate the finding in the brainSCOPE paper - note that this approach uses pseudobulk per individual, within cell type as a measure of variability 2) determine the faction of variance that is attributable to individual, within cell type. The latter is important, because it will determine whether a handful of individuals could be representative for the population. Ideally, we would like to do an intermediate analysis, looking at cell type variability (as in 1) on the individual cell level (as in 2), but this means loading the full dataset into memory, that does not seem doable. 
## This script gathers and plots results

library(variancePartition)
library(data.table)
library(Matrix)
library(corrplot)
library(gridExtra)
dataset_id='BrainSCOPE'
setwd("/Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/")

# Full dataset - healthy only - excluding ROSMAP

data <- read.table("variance_components/variance_partition_full_healthy_sample.csv",header=T,sep=",")
names(data) <- c("biological sex","cell type","cohort","individual","residuals")
# this one includes all the genes
plotVarPart(sortCols(data,last="residuals"), label.angle = 60)

# Check whether the picture looks different in highly expressed genes (c.f. Fig 3)
meta = fread("PEC2_sample_metadata.txt",sep="\t",header=T,data.table=F)

celltypes = gsub(".expr.bed.gz","",list.files("downloaded_input_data/pseudobulk_expr"))
ct=celltypes[1]

temp = fread(sprintf("downloaded_input_data/pseudobulk_expr/%s.expr.bed.gz",ct),data.table=F)
bulk = temp[,c(4,7:(dim(temp)[2]))]
names(bulk)[2:length(names(bulk))] = sprintf("%s_%s",names(bulk)[2:length(names(bulk))],ct)
meta_bulk = meta
meta_bulk = meta_bulk[which(meta_bulk$Individual_ID %in% names(temp)),]
meta_bulk[,"celltype"] = ct

for (ct in celltypes[2:length(celltypes)])
{
temp = fread(sprintf("downloaded_input_data/pseudobulk_expr/%s.expr.bed.gz",ct))
meta_temp = meta
meta_temp = meta_temp[which(meta_temp$Individual_ID%in% names(temp)),]
meta_temp[,"celltype"] = ct
meta_bulk = rbind(meta_bulk,meta_temp)
temp_bulk = temp[,c(4,7:(dim(temp)[2])),with=F]
names(temp_bulk)[2:length(names(temp_bulk))] = sprintf("%s_%s",names(temp_bulk)[2:length(names(temp_bulk))],ct)
bulk = merge(bulk,temp_bulk,by="gene",all=T)
}

# Select those genes that have on average CPM > 5 in the bulk data to include for follow-up (this kind of mimics the selection done in the original paper - they have about 13000 genes left) - but this is done in only the healthy data that we work with

meta_con = meta[which(meta$Disorder == "control" | meta$Disorder == "Control"),]
# we also remove the ROSMAP data, even though we have the pseudobulk data, we do not have the individual level cells so to do a fair comparison we need to start with the same people
meta_con = meta_con[which(meta_con$Cohort != "ROSMAP"),]

# Select all the individual per cell type level bulk data 
selection = c()
for (id in meta_con$Individual_ID)
	selection = c(selection, colnames(bulk)[grep(id,colnames(bulk))])

bulk_con=bulk[,selection]


rsum_expr = rowSums((2^bulk_con)-1,na.rm=T)
avg_rsum_expr = rsum_expr/dim(bulk_con)[2]
genes_high_bulk = bulk[which(avg_rsum_expr > 5),1]

data_high_bulk = data[which(rownames(data) %in% genes_high_bulk),]
data_low_expr = data[which(!(rownames(data) %in% genes_high_bulk)),]

My_Theme = theme(axis.text.x = element_text(size = 10), axis.title.y = element_text(size = 12), plot.title = element_text(size=12))
pdf("variance_components/Violin_pseudobulk.pdf")
# These figures are just to replicate the original paper. In what follows we will use the healthy data only.
p1 <- plotVarPart(sortCols(data,last="residuals"), col=c("#E87D72","#FF000D","#DDB5B5","#FF000D","#D9D9D9"), label.angle = 60,ylab="% variance explained",main="all genes") + My_Theme
p2 <- plotVarPart(sortCols(data_high_bulk,last="residuals"), col=c("#E87D72","#FF000D","#DDB5B5","#FF000D","#D9D9D9"), label.angle = 60,main="highly expressed genes") + My_Theme 
p3 <- plotVarPart(sortCols(data_low_expr,last="residuals"), col=c("#E87D72","#FF000D","#DDB5B5","#FF000D","#D9D9D9"), label.angle = 60,main="lowly expressed genes") + My_Theme

grid.arrange(p1,p2,p3,nrow=1)

dev.off()
# Per celltype; note that within individual variance is larger now that we are using single cell data rather than pseudobulk
# Residual variance (a.o) captures the within-individual variance.

celltypes = gsub(".csv","",gsub("variance_partition_","",list.files("variance_components","variance_partition_*")))
celltypes = celltypes[1:24]

for (ct in celltypes)
{
data <- read.table(sprintf("variance_components/variance_partition_%s.csv",ct),header=T,sep=",")
pdf(sprintf("variance_components/Within_cell_type_variance_%s.pdf",ct))
print(plotVarPart(sortCols(data), label.angle = 60))
dev.off()
data_high = data[which(rownames(data) %in% genes_high_bulk),]
pdf(sprintf("variance_components/Within_cell_type_variance_%s_highly_expressed.pdf",ct))
print(plotVarPart(sortCols(data_high), label.angle = 60))
dev.off()
data_low = data[which(!(rownames(data) %in% genes_high_bulk)),]
pdf(sprintf("variance_components/Within_cell_type_variance_%s_low_expressed.pdf",ct))
print(plotVarPart(sortCols(data_low), label.angle = 60))
dev.off()
if (ct == celltypes[1])
{
cts = rep(ct,dim(data)[1])
data_wide = as.data.frame(cbind(data[,"Individual_ID"],cts))
colnames(data) = sprintf("%s_%s",colnames(data),celltypes[1])
data_merge = data
}
if (ct != celltypes[1]) # not the first cell type
{
cts = rep(ct,dim(data)[1])
data_sub = as.data.frame(cbind(data[,"Individual_ID"],cts))
data_wide = rbind(data_wide,data_sub)
colnames(data) = sprintf("%s_%s",colnames(data),ct)
data_merge = transform(merge(data,data_merge,by=0,all=TRUE), row.names=Row.names, Row.names=NULL)
}

# Preliminary conclusion: genes with the highest expression (NOTE = highest variance due to the mean-variance relationship) tend to show a higher proportion of variance attributed to the individual. Median of highly expression genes is higher than the median of low expressed genes (defined as CPM <= 5 in bulk data). Mann-Whitney-Wilcox test all significant (but no direction of effect obtained from this, just different distributions - visually, this would translate into higher variance explained by individual in the higher expressed genes, I suspect this is a power issue)
data[,"group"] = (rownames(data) %in% genes_high_bulk)
print(wilcox.test(data[,sprintf("Individual_ID_%s",ct)] ~ data[,"group"]), paired=FALSE)

}

data_merge = data_merge[,grep("Individual_ID",colnames(data_merge))]
colnames(data_merge) = gsub("Individual_ID_","",colnames(data_merge))
# replace NAs with zeros for now - strictly speaking these should be removed as it places a high number of zeros that are not measured
data_merge = apply(data_merge, 2, function(x) { x[ is.na(x) ] <- 0; x})

# Make a violin plot of all (variances explained by individual for) genes, categorize per celltype. 
colnames(data_merge) = c("VIP","Sst + Sst Chodl","Sncg","SMC","Pax6","PC","Oligo","OPC","Micro PVM","Lamp5","Lamp5 Lhx6","L6b","L6 IT","L6 IT Car3","L6 CT","L5 IT","L5 ET","L5/6 NP","L4 IT","L2/3 IT","Immune","Endo + VLMC","Chandelier + Pvalb","Astro")
pdf(sprintf("variance_components/Violin_indivual_variance_per_cell_type_all_expr_%s.pdf",dataset_id))
plotVarPart(data_merge[,rev(colnames(data_merge))], col=rep("#FF000D",24), label.angle = 60,na.rm=T,ylab="% variance explained by individual") + My_Theme
dev.off()

data_merge_high=data_merge[which(rownames(data_merge) %in% genes_high_bulk),]

colnames(data_merge_high) = c("VIP","Sst + Sst Chodl","Sncg","SMC","Pax6","PC","Oligo","OPC","Micro PVM","Lamp5","Lamp5 Lhx6","L6b","L6 IT","L6 IT Car3","L6 CT","L5 IT","L5 ET","L5/6 NP","L4 IT","L2/3 IT","Immune","Endo + VLMC","Chandelier + Pvalb","Astro")

pdf(sprintf("variance_components/Violin_indivual_variance_per_cell_type_high_expr_%s.pdf",dataset_id))
plotVarPart(data_merge_high[,rev(colnames(data_merge_high))], col=rep("#FF000D",24), label.angle = 60,na.rm=T,ylab="% variance explained by individual") + My_Theme
dev.off()

# For completeness: visually very similar to the "all genes" image
data_merge_low = data_merge[which(!(rownames(data_merge) %in% genes_high_bulk)),]
colnames(data_merge_low) = c("VIP","Sst + Sst Chodl","Sncg","SMC","Pax6","PC","Oligo","OPC","Micro PVM","Lamp5","Lamp5 Lhx6","L6b","L6 IT","L6 IT Car3","L6 CT","L5 IT","L5 ET","L5/6 NP","L4 IT","L2/3 IT","Immune","Endo + VLMC","Chandelier + Pvalb","Astro")

pdf(sprintf("variance_components/Violin_indivual_variance_per_cell_type_low_expr_%s.pdf",dataset_id))
plotVarPart(data_merge_low[,rev(colnames(data_merge_low))], col=rep("#FF000D",24), label.angle = 60,na.rm=T,ylab="% variance explained by individual") + My_Theme
dev.off()

lowest_sum = read.table(sprintf("variance_components/variance_partition_%s.csv",celltypes[1]),header=T,sep=",")
lowest_sum[,sprintf('rank_%s',celltypes[1])] = rank(lowest_sum['Individual_ID']) # for the first we keep all the data, to keep it a dataframe
lowest_sum_high = lowest_sum[which(row.names(lowest_sum) %in% genes_high_bulk),]
highest_gene[1] = rownames(lowest_sum)[which(lowest_sum$Individual_ID == max(lowest_sum$Individual_ID))]
highest_gene_high[1] = rownames(lowest_sum_high)[which(lowest_sum_high$Individual_ID == max(lowest_sum_high$Individual_ID))]

for (i in c(2:24))
{
	data1 <- read.table(sprintf("variance_components/variance_partition_%s.csv",celltypes[i]),header=T,sep=",")
	highest_gene[i] = rownames(data1)[which(data1$Individual_ID == max(data1$Individual_ID))]
	data1[,sprintf('rank_%s',celltypes[i])] = rank(data1['Individual_ID'])
	
	data1_high = data1[which(row.names(data1) %in% genes_high_bulk),]
	highest_gene_high[i] = rownames(data1_high)[which(data1_high$Individual_ID == max(data1_high$Individual_ID))]
	data1_high[,sprintf('rank_%s',celltypes[i])] = rank(data1_high['Individual_ID'])
	
	lowest_sum = merge(lowest_sum,data1,by='row.names',all=T)
	rownames(lowest_sum) = lowest_sum[,'Row.names']
	lowest_sum_high = merge(lowest_sum_high,data1_high[which(row.names(data1) %in% genes_high_bulk),],by='row.names',all=T)
	rownames(lowest_sum_high) = lowest_sum_high[,'Row.names']
	print(sprintf("including cell type %s, Ngenes is now %s,%s", celltypes[i],dim(lowest_sum)[1],dim(lowest_sum_high)[1]))
}

lowest_sum[,"average_ranks"] = rowMeans(lowest_sum[,grep("rank",colnames(lowest_sum))],na.rm=T)
lowest_sum_high[,"average_ranks"] = rowMeans(lowest_sum_high[,grep("rank",colnames(lowest_sum_high))],na.rm=T)


# Correlate the percentage of variance that is attributed to the individual within cell types to each other, and to the overal individually explained variation
# Also comparing the pseudobulk results to the single cell results (i.e. ranking of variance attributable to individuals over all cell types)
# We do this on all genes, and subsetting to the genes that have high enough expression (based on the pseudobulk data)
# Finally, we compute correlation and also overlap in subsets of genes that have a high estimate of individual variance
# This leads to 2 versions for correlations, high (expression) cutoff for high expression is 5 CPM (following the original paper) in all remaining genes
# We also have 2 versions for set overlap (we check the overlap between the highly variable sets; this does not make sense to do for all genes)

cormatrix_all = matrix(NA,nrow=25,ncol=25,dimnames=list(c(celltypes,"bulk"),c(celltypes,"bulk")))
cormatrix_high = matrix(NA,nrow=25,ncol=25,dimnames=list(c(celltypes,"bulk"),c(celltypes,"bulk")))

# setmatrix will contain Jaccard indices of overlap of genes that explain at least 10% variance in both cell types
# setmatrix_N will contain the actual number of overlapping genes
setmatrix_highvar = matrix(NA,nrow=25,ncol=25,dimnames=list(c(celltypes,"bulk"),c(celltypes,"bulk")))
setmatrix_highvar_high = matrix(NA,nrow=25,ncol=25,dimnames=list(c(celltypes,"bulk"),c(celltypes,"bulk")))
setmatrix_N = matrix(NA,nrow=25,ncol=25,dimnames=list(c(celltypes,"bulk"),c(celltypes,"bulk")))
setmatrix_N_high = matrix(NA,nrow=25,ncol=25,dimnames=list(c(celltypes,"bulk"),c(celltypes,"bulk")))

highvarsetsize = vector(mode="numeric",length=25)
highvarsetsize_high = vector(mode="numeric",length=25)

bulk_varpart = read.table("variance_components/variance_partition_full_healthy_sample.csv",header=T,sep=",")
bulk_varpart_high = bulk_varpart[which(rownames(bulk_varpart) %in% genes_high_bulk),]

# Variance attributable to Individual in the bulk data is generally a bit lower than in the individual cell types - here we choose to select those genes that have a variance attributed to individual_ID of at least 10%
bulk_varpart_highvar = bulk_varpart[which(bulk_varpart$Individual_ID > 0.1),]
bulk_varpart_high_highvar = bulk_varpart_high[which(bulk_varpart_high$Individual_ID > 0.1),]

set3_0.1var = rownames(bulk_varpart_highvar)
set3_high_0.1var = rownames(bulk_varpart_high_highvar)
highvarsetsize[25] = length(set3_0.1var)
highvarsetsize_high[25] = length(set3_high_0.1var)

# get a list of genes that show the highest variation per cell type
# get a list of genes that show the largest variation across all cell type
highest_gene = vector(mode="character",length=24)
highest_gene_high = vector(mode="character",length=24)


# 
for (i in c(1:24))
{
data1 <- read.table(sprintf("variance_components/variance_partition_%s.csv",celltypes[i]),header=T,sep=",")
data1_high = data1[which(rownames(data1) %in% genes_high_bulk),]

set1_0.1var = rownames(data1[which(data1$Individual_ID > 0.1),])
set1_high_0.1var = rownames(data1_high[which(data1_high$Individual_ID > 0.1),])

highvarsetsize[i] = length(set1_0.1var)
highvarsetsize_high[i] = length(set1_high_0.1var)

for (j in c(1:max(i,1)))
{
data2 <- read.table(sprintf("variance_components/variance_partition_%s.csv",celltypes[j]),header=T,sep=",")
data2_high = data2[which(rownames(data2) %in% genes_high_bulk),]
set2_0.1var = rownames(data2[which(data2$Individual_ID > 0.1),])
set2_high_0.1var = rownames(data2_high[which(data2_high$Individual_ID > 0.1),])

data_high = merge(data1_high,data2_high,by='row.names')
data_all = merge(data1,data2,by='row.names',all=T)
cormatrix_high[i,j] <- cor.test(data_high[,'Individual_ID.x'],data_high[,'Individual_ID.y'],method="spearman")$estimate
cormatrix_all[i,j] <- cor.test(data_all[,'Individual_ID.x'],data_all[,'Individual_ID.y'],method="spearman")$estimate

intersection = intersect(set1_0.1var,set2_0.1var)
setmatrix_N[i,j] = length(intersection)
setmatrix_highvar[i,j] = length(intersection)/(length(set1_0.1var) + length(set2_0.1var) - length(intersection))
intersection_high = intersect(set1_high_0.1var,set2_high_0.1var)
setmatrix_N_high[i,j] = length(intersection_high)
setmatrix_highvar_high[i,j] = length(intersection_high)/(length(set1_high_0.1var) + length(set2_high_0.1var) - length(intersection_high))
print(sprintf("%i,%i done",i,j))
}
# As a final step we compute overlap with pseudobulk; note that this is stored in [23,i] ~ [i,23] but reordering allows for faster computation since we compute the lower diagonal
data_bulk_combined = merge(bulk_varpart,data1, by='row.names',all=T)
data_bulk_high_combined = merge(bulk_varpart_high, data1_high,by='row.names',all=T)

cormatrix_high[25,i] = cor.test(data_bulk_high_combined[,'Individual_ID.x'],data_bulk_high_combined[,'Individual_ID.y'],method="spearman")$estimate
cormatrix_all[25,i] = cor.test(data_bulk_combined[,'Individual_ID.x'],data_bulk_combined[,'Individual_ID.y'],method="spearman")$estimate

intersection = intersect(set1_0.1var,set3_0.1var)
intersection_high = intersect(set1_high_0.1var,set3_high_0.1var)
setmatrix_highvar[25,i] = length(intersection)/(length(set1_0.1var) + length(set3_0.1var) - length(intersection))
setmatrix_highvar_high[25,i] = length(intersection_high)/(length(set1_high_0.1var) + length(set3_high_0.1var) - length(intersection_high))
print(sprintf("cell type %s done",celltypes[i]))
cormatrix_all[25,25] = 1
cormatrix_high[25,25] = 1
setmatrix_highvar[25,25] = 1
setmatrix_highvar_high[25,25] = 1
}

write.table(cormatrix_high,"variance_components/cormatrix_high_expr.txt",col.names=T,row.names=T)
write.table(cormatrix_all,"variance_components/cormatrix_all.txt",col.names=T,row.names=T)
write.table(setmatrix_highvar,"variance_components/Jaccard_setoverlap_all.txt",col.names=T,row.names=T)
write.table(setmatrix_highvar_high,"variance_components/Jaccard_setoverlap_high_expr.txt", col.names=T, row.names=T)
write.table(setmatrix_N,"variance_components/Ngenes_overlap.txt", col.names=T, row.names=T)
write.table(setmatrix_N_high,"variance_components/Ngenes_overlap_high_expr.txt", col.names=T, row.names=T)

cormatrix_high = as.matrix(read.table("variance_components/cormatrix_high_expr.txt",row.names=1))
cormatrix_all = as.matrix(read.table("variance_components/cormatrix_all.txt",row.names=1))
setmatrix_highvar = as.matrix(read.table("variance_components/Jaccard_setoverlap_all.txt",row.names=1))
setmatrix_highvar_high = as.matrix(read.table("variance_components/Jaccard_setoverlap_high_expr.txt", row.names=1))
setmatrix_N = as.matrix(read.table("variance_components/Ngenes_overlap.txt",row.names=1))
setmatrix_N_high = as.matrix(read.table("variance_components/Ngenes_overlap_high_expr.txt",row.names=1))


# lower matrix correlations, upper matrix Jaccard - labeled by Ngenes
# the pmax method works because the upper diagonal contains NAs, and the transpose of the matrix fills the upper half
# diagonals are 1 for both matrices
cor_Lhigh_set_Uhigh = pmax(cormatrix_high,t(setmatrix_highvar_high),na.rm=T)

colnames(cor_Lhigh_set_Uhigh) = rev(c("Bulk","VIP","Sst + Sst Chodl","Sncg","SMC","Pax6","PC","Oligo","OPC","Micro PVM","Lamp5","Lamp5 Lhx6","L6b","L6 IT","L6 IT Car3","L6 CT","L5 IT","L5 ET","L5/6 NP","L4 IT","L2/3 IT","Immune","Endo + VLMC","Chandelier + Pvalb","Astro"))
rownames(cor_Lhigh_set_Uhigh) = colnames(cor_Lhigh_set_Uhigh)
colnames(setmatrix_N_high) = colnames(cor_Lhigh_set_Uhigh)
rownames(setmatrix_N_high) = colnames(setmatrix_N_high)
pdf("variance_components/overlap_individual_variance_genes.pdf")
corrplot.mixed(cor_Lhigh_set_Uhigh,upper="color", lower="circle", outline=T, is.cor=FALSE,addgrid.col="white",col.lim=c(-0.3,1),tl.col="black",tl.cex=0.7,cl.length=14,tl.pos="lt")
dev.off()

# mean correlation
test=cormatrix_high
for (i in 1:25)
test[i,i] = NA

mean(test[1:24,1:24],na.rm=T)
mean(test[25,],na.rm=T)
# same plot when including all genes

cor_L_set_U = pmax(cormatrix_all,t(setmatrix_highvar),na.rm=T)

colnames(cor_Lhigh_set_Uhigh) = rev(c("Bulk","VIP","Sst + Sst Chodl","Sncg","SMC","Pax6","PC","Oligo","OPC","Micro PVM","Lamp5","Lamp5 Lhx6","L6b","L6 IT","L6 IT Car3","L6 CT","L5 IT","L5 ET","L5/6 NP","L4 IT","L2/3 IT","Immune","Endo + VLMC","Chandelier + Pvalb","Astro"))
rownames(cor_L_set_U) = colnames(cor_L_set_U)
pdf("variance_components/overlap_individual_variance_genes_all.pdf")
corrplot.mixed(cor_L_set_U,upper="color", lower="circle", outline=T, is.cor=FALSE,addgrid.col="white",col.lim=c(0,1),tl.col="black",tl.cex=0.7,cl.length=14,tl.pos="lt")
dev.off()

test=cormatrix_all
for (i in 1:25)
test[i,i] = NA

mean(test[1:24,1:24],na.rm=T)
mean(test[25,],na.rm=T)

scQTLgenes=read.table("results/science.adi5199_data_s15.csv",sep=",",header=T,na.strings="")
colnames(scQTLgenes)[1] = "Astro"
colnames(scQTLgenes)[which(colnames(scQTLgenes)=="Chandelier_Pvalb")] = "Chandelier__Pvalb"
colnames(scQTLgenes)[which(colnames(scQTLgenes)=="SST_SST.Chodl")] = "Sst__Sst.Chodl"
colnames(scQTLgenes)[which(colnames(scQTLgenes)=="Micro_PVM")] = "Micro.PVM"


# Test whether the explained variance is sigificantly higher in the scQTL genes compared to other genes; we use a wilcox test
enrich_sQTL_W = vector(mode="numeric",length=24)
varsetsize_eQTL = vector(mode="numeric",length=24)
for (i in c(1:22))
{
data <- read.table(sprintf("results/variance_partition_%s.csv",celltypes[i]),header=T,sep=",")	
data[,"scQTL"] = 0
if (celltypes[i] %in% colnames(scQTLgenes))
{
data[which(rownames(data) %in% scQTLgenes[,celltypes[i]]),"scQTL"] = 1
varsetsize_eQTL[i] = sum(data[,"scQTL"])
enrich_sQTL_W[i] = wilcox.test(data[,"Individual_ID"]~data[,"scQTL"])$p.value
}
}

# Negative correlation between the amount of scQTLs and the signficance of enrichment (as expected)
cor.test(enrich_sQTL,varsetsize_eQTL)
# No correlation between the amount of highly variable genes with > 0.1 variance attributable to the individual and the amount of scQTLs
cor.test(highvarsetsize[1:22],varsetsize_eQTL)
cor.test(highvarsetsize_high[1:22],varsetsize_eQTL)

# Test whether the variance distribution is related to the number of individuals per cell type
# We need to go back to the original combined data files to get the number of individuals contributing
# Function to extract only one object

extractorRData <- function(file, object) {
      #' Function for extracting an object from a .rda file created by R's save() command
      #' Inputs: RData file, object name
      E <- new.env()
      load(file=file, envir=E)
      return(get(object, envir=E, inherits=F))
    }

Nindivs = vector(mode="numeric",length=24)
Ncohorts = vector(mode="numeric",length=24)
for (i in c(1:24))
{
ct = celltypes[i]
data <- read.table(sprintf("results/variance_partition_%s.csv",celltypes[i]),header=T,sep=",")	
meta_ct = extractorRData(sprintf("snrna_expr_matrices/combined_ct_%s.rda",ct), "meta_indiv")
Nindivs[i] = dim(table(meta_ct$Cohort,meta_ct$Individual_ID))[2]
Ncohorts[i] = dim(table(meta_ct$Cohort,meta_ct$Individual_ID))[1]
}

# Most cohorts contribute to each cell type but not each individual - Immune cells,L5.ET, SMC and Pax6 are represented by less than half of the individuals 
names(Nindivs) = celltypes
names(Ncohorts) = celltypes
table(Ncohorts)
table(Nindivs)

# The percentage of genes with reasonable percentage (>0.1) of variance explained does not correlate with the number of individuals that contribute, but does correspond to the number of scQTLs that can be detected
cor.test(highvarsetsize[1:24],Nindivs)
cor.test(highvarsetsize_high[1:24],Nindivs)
cor.test(varsetsize_eQTL,Nindivs)
