# Combining the N=5 and N=10 data
setwd("~/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/CMC_subsets")
library(UpSetR)
library(ggplot2)
library(paletteer)
library(ComplexHeatmap)
library(stringr)
library(ggpubr)
library(ggsignif)

methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")
# combine the average data for N=5 and N=10
outmatrix_avg_N5 = data.frame(read.table("avg_correlations_per_method_cluster_size_N5.txt",header=T))
outmatrix_avg_N10 = data.frame(read.table("avg_correlations_per_method_cluster_size_N10.txt",header=T))

outmatrix_avg_N5$grouping = factor(sprintf("C%s%s",outmatrix_avg_N5$samplingscheme,outmatrix_avg_N5$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))
outmatrix_avg_N10$grouping = factor(sprintf("C%s%s",outmatrix_avg_N10$samplingscheme,outmatrix_avg_N10$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))

outmatrix_avg_N5$numcells_fact = factor(outmatrix_avg_N5$numcells,levels=c(20,50,100,200,500,1000))
outmatrix_avg_N10$numcells_fact = factor(outmatrix_avg_N10$numcells,levels=c(20,50,100,200,500,1000))

outmatrix_avg_N5_b = outmatrix_avg_N5[which(outmatrix_avg_N5$samplingscheme=="b"),]
outmatrix_avg_N5_r = outmatrix_avg_N5[which(outmatrix_avg_N5$samplingscheme=="r"),]
total_avg_N5 = merge(outmatrix_avg_N5_r,outmatrix_avg_N5_b,by=c("method","ct","numcells","numcells_fact"))

outmatrix_avg_N10_b = outmatrix_avg_N10[which(outmatrix_avg_N10$samplingscheme=="b"),]
outmatrix_avg_N10_r = outmatrix_avg_N10[which(outmatrix_avg_N10$samplingscheme=="r"),]
total_avg_N10 = merge(outmatrix_avg_N10_r,outmatrix_avg_N10_b,by=c("method","ct","numcells","numcells_fact"))

# first merge then subselect again by overlapping values to create a long format (this order, otherwise samplingscheme = r includes more dots)
total_avg_select_N5 = total_avg_N5[,c("method","ct","numcells","numcells_fact")]
total_avg_N5_r = merge(outmatrix_avg_N5_r,total_avg_select_N5,all=F)
total_avg_N5_b = merge(outmatrix_avg_N5_b,total_avg_select_N5,all=F)
total_avg_N5_rb=rbind(total_avg_N5_r,total_avg_N5_b)

total_avg_select_N10 = total_avg_N10[,c("method","ct","numcells","numcells_fact")]
total_avg_N10_r = merge(outmatrix_avg_N10_r,total_avg_select_N10,all=F)
total_avg_N10_b = merge(outmatrix_avg_N10_b,total_avg_select_N10,all=F)
total_avg_N10_rb=rbind(total_avg_N10_r,total_avg_N10_b)

for (method in methods)
{
pdf(sprintf("Avg_cor_by_grouping_N5_%s.pdf",method))
p <- ggplot(outmatrix_avg_N5[which(outmatrix_avg_N5$method == method),], aes(x=grouping,y=avg_cor,col=ct)) + geom_point() + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()

pdf(sprintf("Avg_cor_by_grouping_N10_%s.pdf",method))
p <- ggplot(outmatrix_avg_N10[which(outmatrix_avg_N10$method == method),], aes(x=grouping,y=avg_cor,col=ct)) + geom_point() + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()
}


outmatrix_avg_N10_r$numind = "N=10"
outmatrix_avg_N5_r$numind = "N=5"

# first merge then subselect again by the number of individuals to create a long format (this order, otherwise N=10 includes more dots)
total_temp = merge(outmatrix_avg_N5_r,outmatrix_avg_N10_r, by=c("method","ct","numcells"),all=F)
total_select = total_temp[,c("method","ct","numcells")]
# to include, all those that match on total by method,ct and numcells
total_5 = merge(outmatrix_avg_N5_r,total_select,all=F)
total_10 = merge(outmatrix_avg_N10_r,total_select,all=F)
total_long=rbind(total_5,total_10)
# ordering according to size rather than alphabet
total_long$numind = factor(total_long$numind, levels=c("N=5","N=10"))
total_long$numcells_fact = factor(total_long$numcells, levels=c(20,50,100,200,500,1000))

for (method in methods)
{
print(method)
print(t.test(total_avg_N5[which(total_avg_N5$method==method),"avg_cor.x"], total_avg_N5[which(total_avg_N5$method==method),"avg_cor.y"],paired=T))
}

for (method in methods)
{
print(method)
print(t.test(total_avg_N10[which(total_avg_N10$method==method),"avg_cor.x"], total_avg_N10[which(total_avg_N10$method==method),"avg_cor.y"],paired=T))
}



# Visualising the increase in gene ranking stability when increasing from 5 to 10 individuals - keeping the cluster size the same, for random cell selection

for (method in methods)
{
print(method)
pdf(sprintf("Corrs_N5_N10_%s.pdf",method))
plot(total_temp[which(total_temp$method == method),"avg_cor.x"],total_temp[which(total_temp$method == method),"avg_cor.y"], xlab="Gene ranking stability N=5", ylab="Gene ranking stability N=10") 
abline(a=0,b=1,col="red")
tt=t.test(total_temp[which(total_temp$method == method),"avg_cor.x"],total_temp[which(total_temp$method == method),"avg_cor.y"],paired=T)
#print(tt)
dev.off()
compare_means(method="t.test",paired=T,data=total_long[which(total_long$method==method),],group.by="numcells",avg_cor~numind)
pdf(sprintf("Violinplots_N5_vs_N10_%s.pdf",method))

p <- ggplot(total_long[which(total_long$method==method),],aes(x=numcells_fact,y=avg_cor,grouping=numind)) + geom_violin(position=position_dodge(0.8),aes(fill=numind)) + geom_point(position=position_jitterdodge(0.15),cex=0.5) +  labs(x="Cluster size", y="Gene ranking stability", title=sprintf("Gene ranking stability dependence on number of individuals: %s",method), fill="# individuals") + scale_y_continuous(limits = c(0,1)) + stat_compare_means(method="t.test",paired=T,label="p.format",cex=3) + theme_bw() 
print(p)
dev.off()
for (j in c(20,50,100,200,500,1000))
# check whether the p-values provided by R are actually the same: 
print(t.test(total_temp[which(total_temp$method==method & total_temp$numcells==j),"avg_cor.x"],total_temp[which(total_temp$method==method & total_temp$numcells==j),"avg_cor.y"],paired=T))

}

# Visualising the similarity of gene ranking stability (separately for 5 and 10 individuals) keeping the cluster size the same, for balanced  cell selection

for (method in methods)
{
print(method)
compare_means(method="t.test",paired=T,data=total_avg_N5_rb[which(total_avg_N5_rb$method==method),],group.by="numcells",avg_cor~samplingscheme)
pdf(sprintf("Violinplots_N5_r_vs_b_%s.pdf",method))
p <- ggplot(total_avg_N5_rb[which(total_avg_N5_rb$method==method),],aes(x=numcells_fact,y=avg_cor,grouping=samplingscheme)) + geom_violin(position=position_dodge(0.8),aes(fill=samplingscheme)) + geom_point(position=position_jitterdodge(0.15),cex=0.5) +  labs(x="Cluster size", y="Gene ranking stability", title=sprintf("Gene ranking stability dependence on sampling scheme: %s",method), fill="Sampling scheme") + scale_y_continuous(limits = c(0,1)) + stat_compare_means(method="t.test",paired=T,label="p.format",cex=3) + theme_bw() 
print(p)
dev.off()
for (j in c(20,50,100,200,500,1000))
# check whether the p-values provided by R are actually the same: 
print(t.test(total_avg_N5[which(total_avg_N5$method==method & total_avg_N5$numcells==j),"avg_cor.x"],total_avg_N5[which(total_avg_N5$method==method & total_avg_N5$numcells==j),"avg_cor.y"],paired=T))

#compare_means(method="t.test",paired=T,data=total_avg_N10_rb[which(total_avg_N10_rb$method==method),],group.by="numcells",avg_cor~samplingscheme)
pdf(sprintf("Violinplots_N10_r_vs_b_%s.pdf",method))
p <- ggplot(total_avg_N10_rb[which(total_avg_N10_rb$method==method & total_avg_N10_rb$numcells < 500),],aes(x=numcells_fact,y=avg_cor,grouping=samplingscheme)) + geom_violin(position=position_dodge(0.8),aes(fill=samplingscheme)) + geom_point(position=position_jitterdodge(0.15),cex=0.5) +  labs(x="Cluster size", y="Gene ranking stability", title=sprintf("Gene ranking stability dependence on sampling scheme: %s",method), fill="Sampling scheme") + scale_y_continuous(limits = c(0,1)) + stat_compare_means(method="t.test",paired=T,label="p.format",cex=3) + theme_bw() 
print(p)
dev.off()
for (j in c(20,50,100,200))
# check whether the p-values provided by R are actually the same: 
print(t.test(total_avg_N10[which(total_avg_N10$method==method & total_avg_N10$numcells==j),"avg_cor.x"],total_avg_N10[which(total_avg_N10$method==method & total_avg_N10$numcells==j),"avg_cor.y"],paired=T))

}

cts=unique(outmatrix_avg_N5[,"ct"])

for (ct in cts)
{
pdf(sprintf("Corrs_N5_N10_%s.pdf",ct))
plot(total_temp[which(total_temp$ct == ct),"avg_cor.x"],total_temp[which(total_temp$ct == ct),"avg_cor.y"], xlab=sprintf("Gene ranking stability in cell type %s N=5",ct), ylab=sprintf("Gene ranking stability cell type %s, N=10",ct))
abline(a=0,b=1,col="red")
dev.off()
}

for (method in methods)
{
pdf(sprintf("Gene_ranking_stability_per_method_%s_N5.pdf",method))
p <- ggplot(total_temp[which(total_temp$method == method),],aes(x=numcells,y=avg_cor.x,col=ct)) + geom_point() + geom_line() + theme_bw() + labs(title=sprintf("%s: cell type specific gene ranking stability dependency",method),y="Gene ranking stability across subsets of individuals",x='number of cells per cluster',col="cell type") + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()
pdf(sprintf("Gene_ranking_stability_per_method_%s_N10.pdf",method))
p <- ggplot(total_temp[which(total_temp$method == method),],aes(x=numcells,y=avg_cor.y,col=ct)) + geom_point() + geom_line() + theme_bw() + labs(title=sprintf("%s: cell type specific gene ranking stability dependency",method),y="Gene ranking stability across subsets of individuals",x='number of cells per cluster',col="cell type") + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()

pdf(sprintf("Gene_ranking_stability_per_method_%s_N5N10.pdf",method))
p <- ggplot(total_long[which(total_long$method == method),],aes(x=numcells,y=avg_cor,col=ct,linetype=numind,group=interaction(ct,numind))) + geom_point() + geom_line() + theme_bw() + labs(title=sprintf("%s: cell type specific gene ranking stability dependency",method),y="Gene ranking stability across subsets of individuals",x='number of cells per cluster',col="cell type") + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()

}



}




