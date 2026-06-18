
library(corrplot)
library(plyr)
library(dplyr)
library(stringr)
source("~/Documents/sources/R_sources/corrplot_hack.R")

setwd("~/Documents/projects/scRNA_to_cell_type_benchmark/method_comparison/")
data <- read.table("combined_pvals_ABA.txt",header=T)
# data_zscGWAS <- read.table("~/Documents/projects/scRNA_to_cell_type_benchmark/scGWAS_zscores.txt",header=T)
# the p_scGWAS column is a bit different than the others: either the cell type is not significant (in which case the program returns a Z-score of 0, translated to p=0.5 here) or it is and almost by definition provides super high Z-scores (sometimes so much so that R returns p=0, it implies that Z>16). We need to filter both sides out to get meaningful plots - I suggest we create different categories of significance - at the 0.05 level and at the 0.05 level divided by the number of cell types (19 here). There is no need to correct for the number of traits and/or the number of methods because the goal is to show that we find different results with different inputs. 
data <- data[c(1,2,3,4,5,6,9,7,8,12,11,10,14,15,13,16)]
# here we save a plot as pdf, but for the main picture we need to copy from screen - otherwise the label size is not correct


# another way of comparing is the ranking of cell types, but this will also not work for scGWAS.


for (trait in c("AD","BD_2024","BMI","CAD"))
{
pdf(sprintf("Figure_method_comparison_%s.pdf",trait))
data_sub = data[which(data[,1]==trait),]
celltypes=data_sub[,3]
row.names(data_sub) = celltypes
data_sub2 = data_sub[,grep("p_",colnames(data_sub))]


# colour according to the level of significance (different multiple testing thresholds)
data_pcat = 0*data_sub2
data_pcat[data_sub2 < 0.05] = 1
data_pcat[data_sub2 < 0.05/19] = 2
data_pcat[data_sub2 < 0.05/(19*4)] = 3
data_rank = 0*data_sub2
for (i in c(1:dim(data_sub2)[2]))
	data_rank[,i] = (dim(data_sub2)[1] - (rank(data_sub2[,i])))/dim(data_sub2)[1]
data_rank[,"p_scGWAS"] = rank(data_sub[,"z_scGWAS"])/dim(data_sub)[1]
data_log = -1*log(data_sub2,base=10)
data_log[which(!is.finite(data_log[,"p_scGWAS"])),"p_scGWAS"] = 16

# corrplot(corr=as.matrix(t(data_pcat)), method="color",is.corr=F,pch.cex=0.5,tl.cex = 0.8, tl.col="black",cl.align="l",mar=c(0,1,2,0),na.label=" ",insig='label_sig',col= colorRampPalette(c("white","#FDE725FF","#9FDA3AFF","#1FA187FF"))(4),cl.pos='n',addgrid.col="grey")
# corrplot(corr=as.matrix(t(data_rank)),method="circle",is.corr=F)
colnames(data_pcat) = c("EWCE MAGMA gene property","EWCE MAGMA top 10% gene set","EWCE LDSC top 10% gene set","FUMA cell typing","CELLECT MAGMA","CELLECT LDSC","scGWAS","sclinker","scDRS","EPIC common","EPIC common + rare","Cepo + LDSC")

plot_title = trait
if (trait == "BD_2024")
plot_title = "BD"

if (trait %in% c("BD_2024","BMI")){
data_pcat[,"EPIC common + rare"] = NA
data_rank[,"p_EPIC_joint"] = NA
}
data_rank["VLMC","p_cepo"] = NA
sizevector_remove_NA = as.vector(t(data_rank))


corrplot_hack(corr=as.matrix(t(data_pcat)),method="circle",is.corr=FALSE,size_vector=sizevector_remove_NA,pch.cex=0.5,tl.cex = 0.8, tl.col="black",cl.align="l",mar=c(0,1,1,0), na.label = " ", col=colorRampPalette(c("grey","#FDE725FF","#9FDA3AFF","#1FA187FF"))(4), cl.pos='n',addgrid.col="grey",title=plot_title)


dev.off()
}

# repeat with a reordering of the cells

for (trait in c("AD","BD_2024","BMI","CAD"))
{
pdf(sprintf("Figure_method_comparison_%s_reordered.pdf",trait))
data_sub = data[which(data[,1]==trait),]
celltypes=data_sub[,3]
row.names(data_sub) = celltypes
data_sub2 = data_sub[,grep("p_",colnames(data_sub))]
data_sub3 = data_sub2[c("IT","L4_IT","L5_ET","L5_6_NP","L5_6_IT_Car3","L6b","L6_CT","LAMP5","PAX6","PVALB","SST","VIP","Astrocyte","Oligodendrocyte","OPC","Microglia","Endothelial","Pericyte","VLMC"),]

# colour according to the level of significance (different multiple testing thresholds)
data_pcat = 0*data_sub3
data_pcat[data_sub3 < 0.05] = 1
data_pcat[data_sub3 < 0.05/19] = 2
data_pcat[data_sub3 < 0.05/(19*4)] = 3
data_rank = 0*data_sub3
for (i in c(1:dim(data_sub3)[2]))
	data_rank[,i] = (dim(data_sub3)[1] - (rank(data_sub3[,i])))/dim(data_sub3)[1]
data_rank[,"p_scGWAS"] = rank(data_sub[c("IT","L4_IT","L5_ET","L5_6_NP","L5_6_IT_Car3","L6b","L6_CT","LAMP5","PAX6","PVALB","SST","VIP","Astrocyte","Oligodendrocyte","OPC","Microglia","Endothelial","Pericyte","VLMC"),"z_scGWAS"])/dim(data_sub)[1]
data_log = -1*log(data_sub3,base=10)
data_log[which(!is.finite(data_log[,"p_scGWAS"])),"p_scGWAS"] = 16

# corrplot(corr=as.matrix(t(data_pcat)), method="color",is.corr=F,pch.cex=0.5,tl.cex = 0.8, tl.col="black",cl.align="l",mar=c(0,1,2,0),na.label=" ",insig='label_sig',col= colorRampPalette(c("white","#FDE725FF","#9FDA3AFF","#1FA187FF"))(4),cl.pos='n',addgrid.col="grey")
# corrplot(corr=as.matrix(t(data_rank)),method="circle",is.corr=F)
colnames(data_pcat) = c("EWCE MAGMA gene property","EWCE MAGMA top 10% gene set","EWCE LDSC top 10% gene set","FUMA cell typing","CELLECT MAGMA","CELLECT LDSC","scGWAS","sclinker","scDRS","EPIC common","EPIC common + rare","Cepo + LDSC")

plot_title = trait
if (trait == "BD_2024")
plot_title = "BD"

if (trait %in% c("BD_2024","BMI")){
data_pcat[,"EPIC common + rare"] = NA
data_rank[,"p_EPIC_joint"] = NA
}
data_rank["VLMC","p_cepo"] = NA
sizevector_remove_NA = as.vector(t(data_rank))


corrplot_hack(corr=as.matrix(t(data_pcat)),method="circle",is.corr=FALSE,size_vector=sizevector_remove_NA,pch.cex=0.5,tl.cex = 0.8, tl.col="black",cl.align="l",mar=c(0,1,1,0), na.label = " ", col=colorRampPalette(c("grey","#FDE725FF","#9FDA3AFF","#1FA187FF"))(4), cl.pos='n',addgrid.col="grey",title=plot_title)


dev.off()
}



# Make plots on runtime usage

library(readxl)
library(ggplot2)
library(reshape2)
data_usage <- data.frame(read_excel("~/Documents/projects/scRNA_to_cell_type_benchmark/Supplement/Computation_times/usage_single_cell_methods.xlsx", sheet = 3),row.names=1)
# reorder 
data = data_usage[c(8,9,7,10,5,6,2,3,4,1,11),]


runtime_nGWAS_kscRNA <- function(data_usage,n,k){ 
	return((k*data_usage[,"scRNA"] + n*data_usage[,"GWAS"] + n*k*data_usage[,"Combine"])/3600) }


data_GWAS <- data.frame(runtime_nGWAS_kscRNA(data,1,1),runtime_nGWAS_kscRNA(data,5,1),runtime_nGWAS_kscRNA(data,10,1),runtime_nGWAS_kscRNA(data,25,1), row.names=row.names(data))
colnames(data_GWAS) <- NULL

data_scRNA <- data.frame(runtime_nGWAS_kscRNA(data,1,1),runtime_nGWAS_kscRNA(data,1,5),runtime_nGWAS_kscRNA(data,1,10),runtime_nGWAS_kscRNA(data,1,25), row.names=row.names(data))
colnames(data_scRNA) <- NULL


# prepare for plotting
test = data.frame(cbind(c(1,5,10,25),t(data_GWAS)))
test_long = melt(test, id.vars = "V1", variable.name = "method",value.name="time")
pdf("~/Documents/projects/scRNA_to_cell_type_benchmark/Supplement/Computation_times/Runtime_GWAS.pdf")
p <- ggplot(test_long,aes(V1,time,col=method)) + geom_line() + theme_classic() + xlab(("# GWAS summary stats")) + ylab("run time (hours)") + scale_color_hue(name="method", labels=c("EWCE MAGMA gene property","EWCE MAGMA top 10% gene set","EWCE LDSC top 10% gene set","FUMA cell typing","CELLECT MAGMA","CELLECT LDSC","scGWAS","sclinker","scDRS","EPIC (common + rare)","Cepo + LDSC")) 
print(p)
dev.off()

test = data.frame(cbind(c(1,5,10,25),t(data_scRNA)))
test_long = melt(test, id.vars = "V1", variable.name = "method",value.name="time")
pdf("~/Documents/projects/scRNA_to_cell_type_benchmark/Supplement/Computation_times/Runtime_scRNA.pdf")
p <- ggplot(test_long,aes(V1,time,col=method)) + geom_line() + theme_classic() + xlab(("# snRNA datasets")) + ylab("run time (hours)") + scale_color_hue(name="method", labels=c("EWCE MAGMA gene property","EWCE MAGMA top 10% gene set","EWCE LDSC top 10% gene set","FUMA cell typing","CELLECT MAGMA","CELLECT LDSC","scGWAS","sclinker","scDRS","EPIC (common + rare)","Cepo + LDSC")) 
print(p)
dev.off()

# Make plot including AD and AD_no_APOE (AD results removing the APOE region)

for (trait in c("AD","AD_no_APOE"))
{
pdf(sprintf("Figure_method_comparison_AD_vs_AD_noAPOE_%s.pdf",trait))
data_sub = data[which(data[,1]==trait),]
celltypes=data_sub[,3]
row.names(data_sub) = celltypes
data_sub2 = data_sub[,grep("p_",colnames(data_sub))]


# colour according to the level of significance (different multiple testing thresholds)
data_pcat = 0*data_sub2
data_pcat[data_sub2 < 0.05] = 1
data_pcat[data_sub2 < 0.05/19] = 2
data_pcat[data_sub2 < 0.05/(19*2)] = 3
data_rank = 0*data_sub2
for (i in c(1:dim(data_sub2)[2]))
	data_rank[,i] = (dim(data_sub2)[1] - (rank(data_sub2[,i])))/dim(data_sub2)[1]
data_rank[,"p_scGWAS"] = rank(data_sub[,"z_scGWAS"])/dim(data_sub)[1]
data_log = -1*log(data_sub2,base=10)
data_log[which(!is.finite(data_log[,"p_scGWAS"])),"p_scGWAS"] = 16

data_rank["VLMC","p_cepo"] = NA
sizevector_remove_NA = as.vector(t(data_rank))

# corrplot(corr=as.matrix(t(data_pcat)), method="color",is.corr=F,pch.cex=0.5,tl.cex = 0.8, tl.col="black",cl.align="l",mar=c(0,1,2,0),na.label=" ",insig='label_sig',col= colorRampPalette(c("white","#FDE725FF","#9FDA3AFF","#1FA187FF"))(4),cl.pos='n',addgrid.col="grey")
# corrplot(corr=as.matrix(t(data_rank)),method="circle",is.corr=F)
colnames(data_pcat) = c("EWCE MAGMA gene property","EWCE MAGMA top 10% gene set","EWCE LDSC top 10% gene set","FUMA cell typing","CELLECT MAGMA","CELLECT LDSC","scGWAS","sclinker","scDRS","EPIC common","EPIC common + rare","Cepo + LDSC")

corrplot_hack(corr=as.matrix(t(data_pcat)),method="circle",is.corr=FALSE,size_vector=as.matrix(as.numeric(t(data_rank))),pch.cex=0.5,tl.cex = 0.8, tl.col="black",cl.align="l",mar=c(0,1,1,0),na.label = " ", col=colorRampPalette(c("grey","#FDE725FF","#9FDA3AFF","#1FA187FF"))(4),cl.pos='n',addgrid.col="grey",title=trait)


dev.off()

}