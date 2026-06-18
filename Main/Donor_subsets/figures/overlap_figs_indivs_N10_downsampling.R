setwd("~/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/CMC_subsets")
library(UpSetR)
library(ggplot2)
library(paletteer)
library(ComplexHeatmap)
library(stringr)
library(ggpubr)
library(ggsignif)


# first plot: get the overlap in genes for which rank data is available per method 
# (genes included could be different because of the different filtering criteria)
# this is relevant when we compare the methods, we do not necessarily need these in all the subsets to make the point - consider to include these in the supplement and to show this figure for the ABA for which we compared methods

# two options why genes are missing - filtering and/or not present in the cell type
# to distinguish the two - create upset plot for all the cell types combined (i.e. is the gene contributing to any of the cell types), overlap matrix (jacobian) matrix of ranked or not (per cell type and average), overlap of all cell types 

# Analysis of gene ranking correlations depending on cluster size 
# samplingscheme = r (fully random, keeping differences in contributions of cells between individuals)
# samplingscheme = b (balanced design, choosing the same number of cells per individual)

for (samplingscheme in c('r','b'))
{
for (j in c(20,50,100,200,500,1000))
{
# creating upset plots for each clustersize (separately for "b" and "r"), visualising overlap between methods, separately for each subset
for (k in c(21:25))
{
	dataset_id=sprintf("CMC_subset_%s_C%s%s",k,samplingscheme,j) 
	level="level_1"
	load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))
	venndata = list()
	for (l in c(2:7))
	{
		templist=NULL
		for (p in c(1:length(ct_data)))
			templist = c(templist,as.vector(ct_data[[p]][is.finite(ct_data[[p]][,l]),1]))
		templist = unique(templist)
		venndata = c(venndata,list(templist))
	}
	names(venndata) = c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")
	out = make_comb_mat(venndata)
	pdf(sprintf("Upset_all_celltypes_%s.pdf",dataset_id))
	p <- UpSet((out))
	draw(p)
	dev.off()
}
}
}

for (samplingscheme in c('r','b'))
{
for (j in c(20,50,100,200,500,1000))
{

# creating upset plots for each clustersize (separately for "b" and "r"), visualising overlap the ten different subsets, separately for each method
methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")
for (s in c(1:6))
{
	method=methods[s]
	venndata = list()
	for (k in c(21:25))
	{	
		dataset_id=sprintf("CMC_subset_%s_C%s%s",k,samplingscheme,j) 
		level="level_1"
		load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))
		templist=NULL
		for (p in c(1:length(ct_data)))
			templist = c(templist,as.vector(ct_data[[p]][is.finite(ct_data[[p]][,s+1]),1]))
		templist = unique(templist)
		venndata = c(venndata,list(templist))
	}
	names(venndata) = sprintf("s%s",c(21:25))
	out = make_comb_mat(venndata)
	print(out)
	pdf(sprintf("Upset_all_celltypes_%s_N10_downsampling_C%s%s.pdf",method,samplingscheme,j))
	out_top=out[rev(order(comb_size(out)))][1:10]
	p <- UpSet(out_top,comb_order = rev(order(comb_size(out_top))),left_annotation = upset_left_annotation(out_top,add_numbers=TRUE), top_annotation = upset_top_annotation(out_top, add_numbers = TRUE),row_names_side="left")	
	draw(p)
	dev.off()
}
}
}


for (samplingscheme in c('r','b'))
{
for (j in c(20,50,100,200,500,1000))
{

# New attempt to plot the results per method: as stacked barplot - showing all overlapping genes, unique genes (to one dataset) and genes shared between at least two but not all datasets

methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")
data_barplot = data.frame(matrix(nrow=24,ncol=3,dimnames=list(NULL,c('method','shared','N'))))
data_dots = data.frame(matrix(nrow=60, ncol=2,dimnames=list(NULL, c('method','N'))))
for (s in c(1:6))
{
	method=methods[s]
	venndata = list()
	for (k in c(21:25))
	{	
		dataset_id=sprintf("CMC_subset_%s_C%s%s",k,samplingscheme,j)
		level="level_1"
		load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))
		templist=NULL
		for (p in c(1:length(ct_data)))
			templist = c(templist,as.vector(ct_data[[p]][is.finite(ct_data[[p]][,s+1]),1]))
		templist = unique(templist)
		venndata = c(venndata,list(templist))
	}
	names(venndata) = sprintf("s%s",c(21:25))
	out = make_comb_mat(venndata)
	data_barplot[s,1] = method
	data_barplot[s,2] = "Nall"
	data_barplot[s,3] = attributes(out['11111'])['comb_size']
	
	rowsums = rowSums(attributes(out)['data'][[1]]) 
	
	data_barplot[s+6,1] = method
	data_barplot[s+6,2] = "Nunique"
	data_barplot[s+6,3] = sum(rowsums == 1)
	
	data_barplot[s+12,1] = method
	data_barplot[s+12,2] = "Nlowshared"
	data_barplot[s+12,3] = sum(rowsums > 1 & rowsums < 3)
	
	data_barplot[s+18,1] = method
	data_barplot[s+18,2] = "Nhighshared"
	data_barplot[s+18,3] = sum(rowsums > 5 & rowsums < 5)

	data_dots[((s-1)*5 + 1):((s-1)*5+5),1] = method
	data_dots[((s-1)*5 + 1):((s-1)*5+5),2] = attributes(out)['set_size'][[1]]	
}
data_barplot[,'method'] = factor(data_barplot[,'method'], levels=c("EWCE","FUMA","CELLECT","sclinker","EPIC","Cepo"))
pdf(sprintf("Consistency_of_filtering_N10_downsampling_C%s%s.pdf",samplingscheme,j))
p <- ggplot(data_barplot, aes(fill=shared, y=N, x=method)) + geom_bar(position="stack", stat="identity",colour = "black") + scale_fill_manual(labels = c("fully shared (5 datasets)", "largely shared (3-4 datasets)", "partly shared (2 datasets)", "unique (1 dataset)" ),values=c("#15649CFF", "#E3D6BBFF", "#7296B8FF","#BB5C33FF")) + theme_classic() + geom_jitter(data=data.frame(data_dots),inherit.aes=F,aes(y=N, x=method),pch=1,width=0.2)	+ ylab("Number of overlapping genes after filtering")
print(p)
dev.off()
}
}

outmatrix_all_N10 = data.frame("method"=character(),"ct"=character(),"corrs"=double(),"numcells"=double(),"samplingscheme"=character())
outmatrix_N10 = data.frame("method"=character(),"ct"=character(),"avg_cor"=double(),"dataset"=character(),"numcells"=double(),"samplingscheme"=character())
outmatrix_avg_N10 = data.frame("method"=character(),"ct"=character(),"avg_cor"=double(),"numcells"=double(),"samplingscheme"=character())

for (samplingscheme in c('r','b'))
{
for (j in c(20,50,100,200,500,1000))
{

# compute all correlations between the datasets (within methods)
dataset_id=sprintf("CMC_subset_%s_C%s%s",21,samplingscheme,20) 
load(sprintf("%s_%s_ct_ranks.rda",dataset_id,level)) # datacts wil contain all rankings for all methods and all cell types
datacts=Reduce(function(dtf1, dtf2) merge(dtf1, dtf2, by = "GENE", all = TRUE),
        ct_data)
names(datacts)[-1] = sprintf("%s_s21_C%s%s", names(datacts)[-1],samplingscheme,j)
for (k in c(22:25))
{
dataset_id=sprintf("CMC_subset_%s_C%s%s",k,samplingscheme,j) 
load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))
out=Reduce(function(dtf1, dtf2) merge(dtf1, dtf2, by = "GENE", all = TRUE),
        ct_data)	
names(out)[-1] = sprintf("%s_s%s_C%s%s", names(out)[-1],k,samplingscheme,j)
datacts = merge(datacts,out,by="GENE", all = T)
}

# the following is error prone - not all datasets contain all celltypes, so we take the cell type list from a specific one that contains all types
cts=str_split(gsub(sprintf("%s_rank_",method),"",names(datacts)[grepl("s21",names(datacts),perl=T) & grepl(method,names(datacts),perl=T)]),"_s2",simplify=T)[,1]

methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")


if (samplingscheme=="r")
{
numcells = read.table("../Subsets_cell_type_composition_N10_Cr.txt",sep=',',header=T,row.names=1)
rownames(numcells) = gsub(" ","_",gsub("/","_",rownames(numcells)))
}

if (samplingscheme=="b")
{
numcells = read.table("../Subsets_cell_type_composition_N10_Cb.txt",sep=',',header=T,row.names=1)
rownames(numcells) = gsub(" ","_",gsub("/","_",rownames(numcells)))
}


for (s in c(1:6))
{
	method=methods[s]	
	for (ct in cts)
	{
	if (samplingscheme=="r")
		{	
		selection=which(numcells[ct,grep(sprintf("Cr%s$",j),names(numcells))] >=j)
		if (length(selection) > 0)
			include_subsets = str_split(names(numcells[ct,grep(sprintf("Cr%s$",j),names(numcells))])[selection],"_",simplify=T)[,2]
		if (length(selection) == 0)
			include_subsets=selection		
		}	
	if (samplingscheme=="b")
		{
		selection = which(lapply(lapply(str_split(numcells[ct,grep(sprintf("Cb%s$",j),names(numcells))],"/"),as.integer),sum) >= j)
		if (length(selection) > 0)
			include_subsets = str_split(names(numcells[ct,grep(sprintf("Cb%s$",j),names(numcells))])[selection],"_",simplify=T)[,2]
		if (length(selection) == 0)
			include_subsets=selection
		}
	# print(selection)
	# print(include_subsets)
	if (length(include_subsets) > 1)
		{
		datasub=datacts[,sprintf("%s_rank_%s_s%s_C%s%s",method,ct,include_subsets,samplingscheme,j)]	
		test = cor(datasub,method="spearman", use="pairwise.complete.obs")	
		Nobs = t(!is.na(datasub))%*%(!is.na(datasub))
		n=dim(test)[1]
		outmatrix_all_subset = data.frame(matrix(NA,nrow=(n)*(n-1)/2,ncol=3,dimnames=list(NULL,c(c("method","ct","corrs")))))	
		outmatrix_all_subset['corrs'] = test[lower.tri(test,diag=F)]
		outmatrix_all_subset['method'] = method
		outmatrix_all_subset['ct'] = ct
		outmatrix_all_subset['numcells'] = j
		outmatrix_all_subset['samplingscheme'] = samplingscheme
		
		outmatrix_avg_subset = data.frame(matrix(NA,nrow=1,ncol=3,dimnames=list(NULL,c(c("method","ct","avg_cor")))))	
		outmatrix_avg_subset['method'] = method
		outmatrix_avg_subset['ct'] = ct
		outmatrix_avg_subset['numcells'] =j
		outmatrix_avg_subset['samplingscheme'] = samplingscheme
		outmatrix_avg_subset['avg_cor'] = mean(test[lower.tri(test,diag=F)])
		
		outmatrix0 = data.frame(matrix(NA,nrow=dim(test)[1], ncol=5,dimnames=list(NULL,c(c("method","ct","avg_cor","dataset","avg_overlap")))))
		diag(test) = NA
		diag(Nobs) = NA
		outmatrix0[,'method'] = method
		outmatrix0[,'ct'] = ct
		outmatrix0[,'avg_cor'] = rowMeans(test,na.rm=T)
		outmatrix0['avg_overlap'] = rowMeans(Nobs,na.rm=T)
		print(row.names(test))
		outmatrix0[,"dataset"] = unlist(str_split(unlist(str_split(row.names(test),"_s"))[seq(2,2*length(row.names(test)),2)],"_C"))[seq(1,2*length(row.names(test)),2)]
		# print(unlist(str_split(unlist(str_split(row.names(test),"_s"))[seq(2,2*length(row.names(test)),2)],"_C"))[seq(1,2*length(row.names(test)),2)])
		outmatrix0[,"numcells"] = j
		outmatrix0[,"samplingscheme"] = samplingscheme
		
		outmatrix_N10 = rbind(outmatrix_N10,outmatrix0)	
		outmatrix_all_N10 = rbind(outmatrix_all_N10, outmatrix_all_subset)
		outmatrix_avg_N10 = rbind(outmatrix_avg_N10, outmatrix_avg_subset)
		}
	}
}

}
}

write.table(outmatrix_all_N10,"all_correlations_per_method_cluster_size_N10.txt",col.names=T,row.names=F,quote=F)
outmatrix_all_N10$grouping = factor(sprintf("C%s%s",outmatrix_all_N10$samplingscheme,outmatrix_all_N10$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))
outmatrix_all_N10$numcells = as.factor(outmatrix_all_N10$numcells)
outmatrix_all_N10$samplingscheme = as.factor(outmatrix_all_N10$samplingscheme)

write.table(outmatrix_N10,"avg_correlations_per_method_per_dataset_cluster_size_N10.txt",col.names=T,row.names=F,quote=F)
outmatrix_N10$grouping = factor(sprintf("C%s%s",outmatrix_N10$samplingscheme,outmatrix_N10$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))

write.table(outmatrix_avg_N10,"avg_correlations_per_method_cluster_size_N10.txt",col.names=T,row.names=F,quote=F)
outmatrix_avg_N10$grouping = factor(sprintf("C%s%s",outmatrix_avg_N10$samplingscheme,outmatrix_avg_N10$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))
outmatrix_avg_N10$numcells = as.factor(outmatrix_avg_N10$numcells)
outmatrix_avg_N10$samplingscheme = as.factor(outmatrix_avg_N10$samplingscheme)


outmatrix_avg_N5_b = outmatrix_avg_N5[which(outmatrix_avg_N5$samplingscheme=="b"),]
outmatrix_avg_N5_r = outmatrix_avg_N5[which(outmatrix_avg_N5$samplingscheme=="r"),]
total_avg_N5 = merge(outmatrix_avg_N5_r,outmatrix_avg_N5_b,by=c("method","ct","numcells"))
# first merge then subselect again by overlapping values to create a long format (this order, otherwise samplingscheme = r includes more dots)
total_avg_select_N5 = total_avg_N5[,c("method","ct","numcells")]
total_avg_N5_r = merge(outmatrix_avg_N5_r,total_avg_select_N5,all=F)
total_avg_N5_b = merge(outmatrix_avg_N5_b,total_avg_select_N5,all=F)
total_avg_N5_rb=rbind(total_avg_N5_r,total_avg_N5_b)
total_avg_N5_rb$samplingscheme= factor(total_avg_N5_rb$samplingscheme, levels=c("r","b"))
total_avg_N5_rb$numcells = factor(total_avg_N5_rb$numcells, levels=c(20,50,100,200,500,1000))

outmatrix_avg_N10_b = outmatrix_avg_N10[which(outmatrix_avg_N10$samplingscheme=="b"),]
outmatrix_avg_N10_r = outmatrix_avg_N10[which(outmatrix_avg_N10$samplingscheme=="r"),]
total_avg_N10 = merge(outmatrix_avg_N10_r,outmatrix_avg_N10_b,by=c("method","ct","numcells"))
# first merge then subselect again by overlapping values to create a long format (this order, otherwise samplingscheme = r includes more dots)

total_avg_select_N10 = total_avg_N10[,c("method","ct","numcells")]
total_avg_N10_r = merge(outmatrix_avg_N10_r,total_avg_select_N10,all=F)
total_avg_N10_b = merge(outmatrix_avg_N10_b,total_avg_select_N10,all=F)
total_avg_N10_rb=rbind(total_avg_N10_r,total_avg_N10_b)
total_avg_N10_rb$samplingscheme= factor(total_avg_N10_rb$samplingscheme, levels=c("r","b"))
total_avg_N10_rb$numcells = factor(total_avg_N10_rb$numcells, levels=c(20,50,100,200,500,1000))

outmatrix_N5_b = outmatrix_N5[which(outmatrix_N5$samplingscheme=="b"),]
outmatrix_N5_r = outmatrix_N5[which(outmatrix_N5$samplingscheme=="r"),]
total_N5 = merge(outmatrix_N5_r, outmatrix_N5_b, by=c("method","ct","numcells","dataset"))


outmatrix_N10_b = outmatrix_N10[which(outmatrix_N10$samplingscheme=="b"),]
outmatrix_N10_r = outmatrix_N10[which(outmatrix_N10$samplingscheme=="r"),]
total_N10 = merge(outmatrix_N10_r, outmatrix_N10_b, by=c("method","ct","numcells","dataset"))
# first merge then subselect again by overlapping values to create a long format (this order, otherwise samplingscheme = r includes more dots)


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
total_long$numcells = factor(total_long$numcells, levels=c(20,50,100,200,500,1000))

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
plot(total[which(total$method == method),"avg_cor.x"],total[which(total$method == method),"avg_cor.y"], xlab="Gene ranking stability N=5", ylab="Gene ranking stability N=10")
abline(a=0,b=1,col="red")
tt=t.test(total[which(total$method == method),"avg_cor.x"],total[which(total$method == method),"avg_cor.y"],paired=T)
#print(tt)
dev.off()
compare_means(method="t.test",paired=T,data=total_long[which(total_long$method==method),],group.by="numcells",avg_cor~numind)
pdf(sprintf("Violinplots_N5_vs_N10_%s.pdf",method))

p <- ggplot(total_long[which(total_long$method==method),],aes(x=numcells,y=avg_cor,grouping=numind)) + geom_violin(position=position_dodge(0.8),aes(fill=numind)) + geom_point(position=position_jitterdodge(0.15),cex=0.5) +  labs(x="Cluster size", y="Gene ranking stability", title=sprintf("Gene ranking stability dependence on number of individuals: %s",method)) + scale_y_continuous(limits = c(0,1)) + stat_compare_means(method="t.test",paired=T,label="p.format",cex=3) + theme_bw()
print(p)
dev.off()
for (j in c(20,50,100,200,500,1000))
# check whether the p-values provided by R are actually the same: 
print(t.test(total[which(total$method==method & total$numcells==j),"avg_cor.x"],total[which(total$method==method & total$numcells==j),"avg_cor.y"],paired=T))

}

# Visualising the similarity of gene ranking stability (separately for 5 and 10 individuals) keeping the cluster size the same, for balanced  cell selection

for (method in methods)
{
print(method)
compare_means(method="t.test",paired=T,data=total_avg_N5_rb[which(total_avg_N5_rb$method==method),],group.by="numcells",avg_cor~samplingscheme)
pdf(sprintf("Violinplots_N5_r_vs_b_%s.pdf",method))
p <- ggplot(total_avg_N5_rb[which(total_avg_N5_rb$method==method),],aes(x=numcells,y=avg_cor,grouping=samplingscheme)) + geom_violin(position=position_dodge(0.8),aes(fill=samplingscheme)) + geom_point(position=position_jitterdodge(0.15),cex=0.5) +  labs(x="Cluster size", y="Gene ranking stability", title=sprintf("Gene ranking stability dependence on sampling scheme: %s",method)) + scale_y_continuous(limits = c(0,1)) + stat_compare_means(method="t.test",paired=T,label="p.format",cex=3) + theme_bw()
print(p)
dev.off()
for (j in c(20,50,100,200,500,1000))
# check whether the p-values provided by R are actually the same: 
print(t.test(total_avg_N5[which(total_avg_N5$method==method & total_avg_N5$numcells==j),"avg_cor.x"],total_avg_N5[which(total_avg_N5$method==method & total_avg_N5$numcells==j),"avg_cor.y"],paired=T))

}



for (ct in cts)
{
pdf(sprintf("Corrs_N5_N10_%s.pdf",ct))
plot(total[which(total$ct == ct),"avg_cor.x"],total[which(total$ct == ct),"avg_cor.y"], xlab=sprintf("Gene ranking stability in cell type %s N=5",ct), ylab=sprintf("Gene ranking stability cell type %s, N=10",ct))
abline(a=0,b=1,col="red")
dev.off()
}

for (method in methods)
{
pdf(sprintf("Gene_ranking_stability_per_method_%s_N5.pdf",method))
p <- ggplot(total[which(total$method == method),],aes(x=numcells,y=avg_cor.x,col=ct)) + geom_point() + geom_line() + theme_bw() + labs(title=sprintf("%s: cell type specific gene ranking stability dependency",method),y="Gene ranking stability across subsets of individuals",x='number of cells per cluster',col="cell type") + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()
pdf(sprintf("Gene_ranking_stability_per_method_%s_N10.pdf",method))
p <- ggplot(total[which(total$method == method),],aes(x=numcells,y=avg_cor.y,col=ct)) + geom_point() + geom_line() + theme_bw() + labs(title=sprintf("%s: cell type specific gene ranking stability dependency",method),y="Gene ranking stability across subsets of individuals",x='number of cells per cluster',col="cell type") + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()

pdf(sprintf("Gene_ranking_stability_per_method_%s_N5.pdf",method))
p <- ggplot(total_long[which(total_long$method == method),],aes(x=numcells,y=avg_cor,col=ct)) + geom_point() + geom_line(aes(linetype=numind)) + theme_bw() + labs(title=sprintf("%s: cell type specific gene ranking stability dependency",method),y="Gene ranking stability across subsets of individuals",x='number of cells per cluster',col="cell type") + scale_y_continuous(limits = c(0,1))
print(p)
dev.off()

}



}




