setwd("~/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/CMC_subsets")
library(UpSetR)
library(ggplot2)
library(paletteer)
library(ComplexHeatmap)
library(stringr)


# first plot: get the overlap in genes for which rank data is available per method 
# (genes included could be different because of the different filtering criteria)
# this is relevant when we compare the methods, we do not necessarily need these in all the subsets to make the point - consider to include these in the supplement and to show this figure for the ABA for which we compared methods

# two options why genes are missing - filtering and/or not present in the cell type
# to distinguish the two - create upset plot for all the cell types combined (i.e. is the gene contributing to any of the cell types), overlap matrix (jacobian) matrix of ranked or not (per cell type and average), overlap of all cell types 

for (k in c(1:10))
{
	dataset_id=sprintf("CMC_subset_%s",k) 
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

methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")
for (s in c(1:6))
{
	method=methods[s]
	venndata = list()
	for (k in c(1:10))
	{	
		dataset_id=sprintf("CMC_subset_%s",k) 
		level="level_1"
		load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))
		templist=NULL
		for (p in c(1:length(ct_data)))
			templist = c(templist,as.vector(ct_data[[p]][is.finite(ct_data[[p]][,s+1]),1]))
		templist = unique(templist)
		venndata = c(venndata,list(templist))
	}
	names(venndata) = sprintf("s%s",c(1:10))
	out = make_comb_mat(venndata)
	print(out)
	pdf(sprintf("Upset_all_celltypes_%s_N5.pdf",method))
	out_top=out[rev(order(comb_size(out)))][1:10]
	p <- UpSet(out_top,comb_order = rev(order(comb_size(out_top))),left_annotation = upset_left_annotation(out_top,add_numbers=TRUE), top_annotation = upset_top_annotation(out_top, add_numbers = TRUE),row_names_side="left")	
	draw(p)
	dev.off()
}


# New attempt to plot the results per method: as stacked barplot - showing all overlapping genes, unique genes (to one dataset) and genes shared between at least two but not all datasets

methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")
data_barplot = data.frame(matrix(nrow=24,ncol=3,dimnames=list(NULL,c('method','shared','N'))))
data_dots = data.frame(matrix(nrow=60, ncol=2,dimnames=list(NULL, c('method','N'))))
for (s in c(1:6))
{
	method=methods[s]
	venndata = list()
	for (k in c(1:10))
	{	
		dataset_id=sprintf("CMC_subset_%s",k) 
		level="level_1"
		load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))
		templist=NULL
		for (p in c(1:length(ct_data)))
			templist = c(templist,as.vector(ct_data[[p]][is.finite(ct_data[[p]][,s+1]),1]))
		templist = unique(templist)
		venndata = c(venndata,list(templist))
	}
	names(venndata) = sprintf("s%s",c(1:10))
	out = make_comb_mat(venndata)
	data_barplot[s,1] = method
	data_barplot[s,2] = "Nall"
	data_barplot[s,3] = attributes(out['1111111111'])['comb_size']
	
	rowsums = rowSums(attributes(out)['data'][[1]]) 
	
	data_barplot[s+6,1] = method
	data_barplot[s+6,2] = "Nunique"
	data_barplot[s+6,3] = sum(rowsums == 1)
	
	data_barplot[s+12,1] = method
	data_barplot[s+12,2] = "Nlowshared"
	data_barplot[s+12,3] = sum(rowsums > 1 & rowsums < 6)
	
	data_barplot[s+18,1] = method
	data_barplot[s+18,2] = "Nhighshared"
	data_barplot[s+18,3] = sum(rowsums > 5 & rowsums < 10)

	data_dots[((s-1)*10 + 1):((s-1)*10+10),1] = method
	data_dots[((s-1)*10 + 1):((s-1)*10+10),2] = attributes(out)['set_size'][[1]]
	}
	
	data_barplot[,'method'] = factor(data_barplot[,'method'], levels=c("EWCE","FUMA","CELLECT","sclinker","EPIC","Cepo"))
	pdf("Consistency_of_filtering_N5.pdf")
	ggplot(data_barplot, aes(fill=shared, y=N, x=method)) + geom_bar(position="stack", stat="identity",colour = "black") + scale_fill_manual(labels = c("fully shared (10 datasets)", "largely shared (6-9 datasets)", "partly shared (2-5 datasets)", "unique (1 dataset)" ),values=c("#15649CFF", "#E3D6BBFF", "#7296B8FF","#BB5C33FF")) + theme_classic() + geom_jitter(data=data.frame(data_dots),inherit.aes=F,aes(y=N, x=method),pch=1,width=0.2)	+ ylab("Number of overlapping genes after filtering")
	dev.off()


# compute all correlations between the datasets (within methods)

load("CMC_subset_1_level_1_ct_ranks.rda") # datacts wil contain all rankings for all methods and all cell types
datacts=Reduce(function(dtf1, dtf2) merge(dtf1, dtf2, by = "GENE", all = TRUE),
        ct_data)
names(datacts)[-1] = sprintf("%s_s1", names(datacts)[-1])
for (k in c(2:10))
{
dataset_id=sprintf("CMC_subset_%s",k) 
load(sprintf("%s_level_1_ct_ranks.rda", dataset_id))
out=Reduce(function(dtf1, dtf2) merge(dtf1, dtf2, by = "GENE", all = TRUE),
        ct_data)	
names(out)[-1] = sprintf("%s_s%s", names(out)[-1],k)
datacts = merge(datacts,out,by="GENE", all = T)
}

# the following is error prone - not all datasets contain all celltypes, so we take the cell type list from a specific one that contains all types
cts=gsub("_s2","",gsub(sprintf("%s_rank_",method),"",names(datacts)[grepl("s2",names(datacts),perl=T) & grepl(method,names(datacts),perl=T)]))

methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")
outmatrix = data.frame("method"=character(),"ct"=character(),"avg_cor"=double(),"dataset"=character())
for (s in c(1:6))
{
	method=methods[s]	
	for (ct in cts)
	{
	datasub=datacts[,names(datacts)[grep(sprintf("%s_rank_%s_s",method,ct),names(datacts))]]
	test = cor(datasub,method="spearman", use="pairwise.complete.obs")	
	Nobs = t(!is.na(datasub))%*%(!is.na(datasub))
	outmatrix0 = data.frame(matrix(NA,nrow=dim(test)[1],ncol=5,dimnames=list(NULL,c(c("method","ct","avg_cor","dataset","avg_overlap")))))
	diag(test) = NA
	diag(Nobs) = NA
	outmatrix0[,'method'] = method
	outmatrix0[,'ct'] = ct
	outmatrix0[,'avg_cor'] = rowMeans(test,na.rm=T)
	outmatrix0['avg_overlap'] = rowMeans(Nobs,na.rm=T)
	outmatrix0[,"dataset"] = as.integer(unlist(str_split(row.names(test),"_s"))[seq(2,2*length(row.names(test)),2)])
	outmatrix = rbind(outmatrix,outmatrix0)	
	}
}

# this plot has the average correlation of one subset against all others on the y-axis
pdf("Gene_ranking_correlations_between_subsets_coloured_per_method_per_subset_N5.pdf")
ggplot(data=outmatrix,mapping=aes(x=ct,y=avg_cor)) + geom_point(aes(col=method)) + theme(axis.text.x = element_text(angle = 90,vjust=0.5,hjust=1)) + xlab("") + ylab("average correlation of gene rankings - one subset against all other subsets")
dev.off()

outmatrix$dataset_factor = as.factor(outmatrix$dataset)

# this plot has the average correlation of one subset against all others on the y-axis
pdf("Gene_ranking_correlations_between_subsets_coloured_per_subset_per_subset_N5.pdf")
ggplot(data=outmatrix,mapping=aes(x=ct,y=avg_cor)) + geom_point(aes(col=dataset_factor,shape=method)) + theme(axis.text.x = element_text(angle = 90,vjust=0.5,hjust=1)) + xlab("") + ylab("average correlation of gene rankings - one subset against all other subsets")
dev.off()

# supplementary plot - colouring by metric and different shapes for the different subsets
pdf("Gene_ranking_correlations_between_subsets_coloured_per_metric_shape_by_subset_N5.pdf")
ggplot(data=outmatrix,mapping=aes(x=ct,y=avg_cor)) + geom_point(aes(shape=dataset_factor,col=method)) + theme(axis.text.x = element_text(angle = 90,vjust=0.5,hjust=1)) + xlab("") + ylab("average correlation of gene rankings - one subset against all other subsets") + scale_shape_manual(values = c(4,8,15,16,17,18,21,22,3,42),guide="none") + scale_y_continuous(limits = c(0, 1)) + labs(col="metric")
dev.off()

numcells = read.table("../Subsets_cell_type_composition_setsize_5.txt",sep=',',header=T,row.names=1)
rownames(numcells) = gsub(" ","_",rownames(numcells))
rownames(numcells) = gsub("/","_",rownames(numcells))
outmatrix[,'ncells'] = NA
for (i in c(1:dim(outmatrix)[1]))
	outmatrix[i,'ncells'] = numcells[outmatrix[i,'ct'],sprintf("subset_%s",outmatrix[i,'dataset'])]

# this plot has the average correlation of one subset against all others on the y-axis
pdf("Gene_ranking_correlations_against_cluster_size_per_subset_N5.pdf")
ggplot(data=outmatrix,mapping=aes(x=ncells,y=avg_cor)) + geom_point(aes(col=ct,pch=method)) + xlab("number of cells in cluster") + ylab("average correlation of gene rankings") + scale_x_continuous(trans='log10')
dev.off()

# this plot has the average correlation of one subset against all others on the y-axis
pdf("Gene_ranking_correlations_against_overlap_size_per_subset_N5.pdf")
ggplot(data=outmatrix,mapping=aes(x=avg_overlap,y=avg_cor)) + geom_point(aes(col=ct,pch=method)) + xlab("average size of gene overlap") + ylab("average correlation of gene rankings") 
dev.off()


# Recreate these plots now averaging over all correlations on the y-axis - maybe this is visually easier to assess. 
outmatrix_avg = data.frame("method"=character(),"ct"=character(),"avg_cor"=double(),"ncells_avg" = double())
i=1
for (ct in cts)
{
	for (s in methods)
		{
			outmatrix_avg[i,'ct'] = ct
			outmatrix_avg[i,'method'] = s
			outmatrix_avg[i,'avg_cor'] = mean(outmatrix[which(outmatrix[,"method"] == s & outmatrix[,"ct"] == ct),'avg_cor'])			
			outmatrix_avg[i,'ncells_avg'] = mean(outmatrix[which(outmatrix[,"method"] == s & outmatrix[,"ct"] == ct),'ncells'])
			i = i + 1
		}
	}
	
# average of all correlations (no differences between subsets visible anymore)
pdf("Gene_ranking_correlations_between_subsets_coloured_per_method_N5.pdf")
ggplot(data=outmatrix_avg,mapping=aes(x=ct,y=avg_cor)) + geom_point(aes(col=method)) + theme(axis.text.x = element_text(angle = 90,vjust=0.5,hjust=1)) + xlab("") + ylab("average correlation of gene rankings")
dev.off()

pdf("Gene_ranking_correlations_between_subsets_against_avg_clustersize_N5.pdf")
ggplot(data=outmatrix_avg,mapping=aes(x=ncells_avg,y=avg_cor)) + geom_point(aes(col=ct,pch=method)) + xlab("number of cells in cluster") + ylab("average correlation of gene rankings") + scale_x_continuous(trans='log10')
dev.off()



# Recreate these plots now averaging over all methods the y-axis - maybe this is visually easier to assess. 
outmatrix_avg_methods = data.frame("ct"=character(),"avg_cor_methods"=double(),"ncells"=double(), "dataset"=double())
i=1
for (ct in cts)
{
	for (k in c(1:10))
		{
			outmatrix_avg_methods[i,'ct'] = ct
			outmatrix_avg_methods[i,'dataset'] = k
			outmatrix_avg_methods[i,'avg_cor_methods'] = mean(outmatrix[which(outmatrix[,"dataset"] == k & outmatrix[,"ct"] == ct),'avg_cor'],na.rm=T)			
			outmatrix_avg_methods[i,'ncells'] = outmatrix[which(outmatrix[,"dataset"] == k & outmatrix[,"ct"] == ct),'ncells'][1]
			i = i + 1
		}
	}
pdf("Gene_ranking_correlations_between_subsets_against_clustersize_all_methods_N5.pdf")
ggplot(data=outmatrix_avg_methods,mapping=aes(x=ncells,y=avg_cor_methods,col=ct)) + geom_point() + xlab("number of cells in cluster") + ylab("average correlation of gene rankings across methods") + scale_x_continuous(trans='log10') + theme_bw()
dev.off()


