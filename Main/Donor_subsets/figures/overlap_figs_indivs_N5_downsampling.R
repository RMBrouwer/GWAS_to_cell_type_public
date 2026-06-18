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

# Analysis of gene ranking correlations depending on cluster size 
# samplingscheme = r (fully random, keeping differences in contributions of cells between individuals)
# samplingscheme = b (balanced design, choosing the same number of cells per individual)

for (samplingscheme in c('r','b'))
{
for (j in c(20,50,100,200,500,1000))
{
# creating upset plots for each clustersize (separately for "b" and "r"), visualising overlap between methods, separately for each subset
for (k in c(1:10))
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
	for (k in c(1:10))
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
	names(venndata) = sprintf("s%s",c(1:10))
	out = make_comb_mat(venndata)
	print(out)
	pdf(sprintf("Upset_all_celltypes_%s_N5_downsampling_C%s%s.pdf",method,samplingscheme,j))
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
	for (k in c(1:10))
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
	data_barplot[s+12,3] = sum(rowsums > 1 & rowsums < 5)
	
	data_barplot[s+18,1] = method
	data_barplot[s+18,2] = "Nhighshared"
	data_barplot[s+18,3] = sum(rowsums > 5 & rowsums < 10)

	data_dots[((s-1)*5 + 1):((s-1)*5+5),1] = method
	data_dots[((s-1)*5 + 1):((s-1)*5+5),2] = attributes(out)['set_size'][[1]]	
}
data_barplot[,'method'] = factor(data_barplot[,'method'], levels=c("EWCE","FUMA","CELLECT","sclinker","EPIC","Cepo"))
pdf(sprintf("Consistency_of_filtering_N5_downsampling_C%s%s.pdf",samplingscheme,j))
p <- ggplot(data_barplot, aes(fill=shared, y=N, x=method)) + geom_bar(position="stack", stat="identity",colour = "black") + scale_fill_manual(labels = c("fully shared (10 datasets)", "largely shared (6-9 datasets)", "partly shared (2-5 datasets)", "unique (1 dataset)" ),values=c("#15649CFF", "#E3D6BBFF", "#7296B8FF","#BB5C33FF")) + theme_classic() + geom_jitter(data=data.frame(data_dots),inherit.aes=F,aes(y=N, x=method),pch=1,width=0.2)	+ ylab("Number of overlapping genes after filtering")
print(p)
dev.off()
}
}

outmatrix_all_N5 = data.frame("method"=character(),"ct"=character(),"corrs"=double(),"numcells"=double(),"samplingscheme"=character())
outmatrix_N5 = data.frame("method"=character(),"ct"=character(),"avg_cor"=double(),"dataset"=character(),"numcells"=double(),"samplingscheme"=character())
outmatrix_avg_N5 = data.frame("method"=character(),"ct"=character(),"avg_cor"=double(),"numcells"=double(),"samplingscheme"=character())


for (samplingscheme in c('r','b'))
{
for (j in c(20,50,100,200,500,1000))
{

# compute all correlations between the datasets (within methods)
dataset_id=sprintf("CMC_subset_%s_C%s%s",1,samplingscheme,20) 
load(sprintf("%s_%s_ct_ranks.rda",dataset_id,level)) # datacts wil contain all rankings for all methods and all cell types
datacts=Reduce(function(dtf1, dtf2) merge(dtf1, dtf2, by = "GENE", all = TRUE),
        ct_data)
names(datacts)[-1] = sprintf("%s_s1_C%s%s", names(datacts)[-1],samplingscheme,j)
for (k in c(2:10))
{
dataset_id=sprintf("CMC_subset_%s_C%s%s",k,samplingscheme,j) 
load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))
out=Reduce(function(dtf1, dtf2) merge(dtf1, dtf2, by = "GENE", all = TRUE),
        ct_data)	
names(out)[-1] = sprintf("%s_s%s_C%s%s", names(out)[-1],k,samplingscheme,j)
datacts = merge(datacts,out,by="GENE", all = T)
}

# the following is error prone - not all datasets contain all celltypes, so we take the cell type list from a specific one that contains all types
cts=str_split(gsub(sprintf("%s_rank_",method),"",names(datacts)[grepl("s2",names(datacts),perl=T) & grepl(method,names(datacts),perl=T)]),"_s2",simplify=T)[,1]

methods=c("FUMA","EWCE","CELLECT","sclinker","EPIC","Cepo")


if (samplingscheme=="r")
{
numcells = read.table("../Subsets_cell_type_composition_N5_Cr.txt",sep=',',header=T,row.names=1)
rownames(numcells) = gsub(" ","_",gsub("/","_",rownames(numcells)))
}

if (samplingscheme=="b")
{
numcells = read.table("../Subsets_cell_type_composition_N5_Cb.txt",sep=',',header=T,row.names=1)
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
		outmatrix0[,"dataset"] = unlist(str_split(unlist(str_split(row.names(test),"_s"))[seq(2,2*length(row.names(test)),2)],"_C"))[seq(1,2*length(row.names(test)),2)]
		outmatrix0[,"numcells"] = j
		outmatrix0[,"samplingscheme"] = samplingscheme
		
		outmatrix_N5 = rbind(outmatrix_N5,outmatrix0)	
		outmatrix_all_N5 = rbind(outmatrix_all_N5, outmatrix_all_subset)
		outmatrix_avg_N5 = rbind(outmatrix_avg_N5, outmatrix_avg_subset)
		}
	}
}

}
}

write.table(outmatrix_all_N5,"all_correlations_per_method_cluster_size_N5.txt",col.names=T,row.names=F,quote=F)
outmatrix_all_N5$grouping = factor(sprintf("C%s%s",outmatrix_all_N5$samplingscheme,outmatrix_all_N5$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))
outmatrix_all_N5$numcells = as.factor(outmatrix_all_N5$numcells)
outmatrix_all_N5$samplingscheme = as.factor(outmatrix_all_N5$samplingscheme)

write.table(outmatrix_N5,"avg_correlations_per_method_per_dataset_cluster_size_N5.txt",col.names=T,row.names=F,quote=F)
outmatrix_N5$grouping = factor(sprintf("C%s%s",outmatrix_N5$samplingscheme,outmatrix_N5$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))
outmatrix_N5$numcells = as.factor(outmatrix_N5$numcells)
outmatrix_N5$samplingscheme = as.factor(outmatrix_N5$samplingscheme)

write.table(outmatrix_avg_N5,"avg_correlations_per_method_cluster_size_N5.txt",col.names=T,row.names=F,quote=F)
outmatrix_avg_N5$grouping = factor(sprintf("C%s%s",outmatrix_avg_N5$samplingscheme,outmatrix_avg_N5$numcells),levels=c("Cr20","Cb20","Cr50","Cb50","Cr100","Cb100","Cr200","Cb200","Cr500","Cb500","Cr1000","Cb1000"))
