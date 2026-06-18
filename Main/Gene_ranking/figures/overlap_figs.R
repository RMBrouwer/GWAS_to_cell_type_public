setwd("~/Documents/projects/scRNA_to_cell_type_benchmark/gene_ranking")
library(UpSetR)
library(ComplexHeatmap)
library(corrplot)

dataset_id="1_Allen_MCA_human_2019"
level="level_2"

load(sprintf("%s_%s_ct_ranks.rda", dataset_id,level))

# write supplementary table 1
test=ct_data[[1]]
for (i in c(2:19))
{
	test = merge(test,ct_data[[i]],by="GENE")
	}
write.table(test,"Supplementary_Table_gene_rankings_Allen_MCA_2019_level_2.csv",col.names=T,row.names=F,quote=F,sep=",")

venndata = list()
for (l in c(2:7))
{
	templist=NULL
	for (p in c(1:length(ct_data)))
		templist = c(templist,as.vector(ct_data[[p]][is.finite(ct_data[[p]][,l]),1]))
	templist = unique(templist)
	venndata = c(venndata,list(templist))
}
	names(venndata) = c("FUMA   ","EWCE   ","CELLECT   ","sclinker   ","EPIC   ","Cepo   ")	
	out = make_comb_mat(venndata)
	
pdf(sprintf("Upset_all_celltypes_%s.pdf",dataset_id))
out_top=out[rev(order(comb_size(out)))][1:10]
p <- UpSet(out_top,comb_order = rev(order(comb_size(out_top))),left_annotation = upset_left_annotation(out_top,add_numbers=TRUE), top_annotation = upset_top_annotation(out_top, add_numbers = TRUE),row_names_side="left")
draw(p)
dev.off()

# per cell type, compute the correlation between ranks (of ranks - this is equivalent to correlating ranks in the overlapping gene set)
listcor_matrices=list()
listcor_matrices_complete=list()
for (cti in 1:length(ct_data))
{
	ct = names(ct_data)[cti]
	cormatrix=cor(ct_data[cti][[1]][,sprintf("%s_rank_%s",c("EWCE","FUMA","CELLECT","sclinker","EPIC","Cepo"),ct)],use="pairwise.complete.obs")
	if (cti==19) # Cepo does not have this cell type and is the final column
		{
		cormatrix2=cor(ct_data[cti][[1]][,sprintf("%s_rank_%s",c("EWCE","FUMA","CELLECT","sclinker","EPIC"),ct)],use="complete.obs")
		temp=cbind(cormatrix2,rep(NA,5))
		cormatrix2=rbind(temp,rep(NA,6))
		}
		else 
		cormatrix2=cor(ct_data[cti][[1]][,sprintf("%s_rank_%s",c("EWCE","FUMA","CELLECT","sclinker","EPIC","Cepo"),ct)],use="complete.obs")
	listcor_matrices[[cti]] = cormatrix
	listcor_matrices_complete[[cti]] = cormatrix2
	pdf(sprintf("Ranking_correlations_%s_%s.pdf",ct,dataset_id))
	corrplot(cormatrix,tl.col="black",tl.cex=0.8,addCoef.col="white")
	dev.off()
}

# compute mean over all cell types and minimum/maximum
arr <- simplify2array(listcor_matrices)
meancor = apply(arr, 1:2, mean, na.rm = TRUE)
arr_complete <- simplify2array(listcor_matrices_complete)
meancor_complete = apply(arr_complete, 1:2, mean, na.rm = TRUE)

pmincor = apply(arr, 1:2, min, na.rm = TRUE)
pmaxcor =  apply(arr, 1:2, max, na.rm = TRUE)
pmincor_complete = apply(arr_complete, 1:2, min, na.rm = TRUE)
pmaxcor_complete = apply(arr_complete, 1:2, max, na.rm = TRUE)


combimatrix <- function(lower,upper) {
	outmatrix = upper
	for (i in c(1:dim(lower)[1]))
		for (j in c(1:i))
			outmatrix[i,j] = lower[i,j]
	return(outmatrix)
}

pdf(sprintf("Average_correlation_of_rank_pairwise_genes_%s.pdf",dataset_id))
rownames(meancor) = c("EWCE rank","FUMA rank","CELLECT rank","sclinker rank","EPIC rank", "Cepo rank")
colnames(meancor) = rownames(meancor)
combi = combimatrix(meancor_complete,meancor)
pmincor_combi = combimatrix(pmincor_complete,pmincor)
pmaxcor_combi = combimatrix(pmaxcor_complete,pmaxcor)

corrplot(combi,diag=FALSE,tl.col="black",tl.cex=0.8)
corrs = sprintf("%s\n",round(combi,2))
corrs[c(1,8,15,22,29,36)] = ""
ranges = sprintf("\n [%s - %s]",round(pmincor_combi,2),round(pmaxcor_combi,2))
ranges[c(1,8,15,22,29,36)] = ""
text(col(combi), nrow(combi)+1-row(combi), corrs, cex=0.8)
text(col(combi), nrow(combi)+1-row(combi), ranges, cex=0.5)
dev.off()

# combining all the data 
data_cor=ct_data[1][[1]][,2:7]
for (cti in 2:length(ct_data))
{
	ct = names(ct_data)[cti]
	data_cor = cbind(data_cor,ct_data[cti][[1]][,2:7])
}

outorder = c("EWCE","FUMA","CELLECT","sclinker","EPIC","Cepo")
outnames=c()
for (metric in outorder)
outnames = c(outnames,sprintf("%s_rank_%s", metric,c("IT","L4_IT","L5_ET","L5_6_NP","L5_6_IT_Car3","L6b","L6_CT","LAMP5","PAX6","PVALB","SST","VIP","Astrocyte","Oligodendrocyte","OPC","Microglia","Endothelial","Pericyte","VLMC")))

outnames = outnames[1:113]

pdf(sprintf("Correlation_of_rank_per_celltype_%s.pdf",dataset_id))
cormatrix=cor(data_cor[,outnames],use="pairwise.complete.obs")
corrplot(cormatrix,tl.col="black",tl.pos='n')
dev.off()


outorder = c("IT","L4_IT","L5_ET","L5_6_NP","L5_6_IT_Car3","L6b","L6_CT","LAMP5","PAX6","PVALB","SST","VIP","Astrocyte","Oligodendrocyte","OPC","Microglia","Endothelial","Pericyte","VLMC")

outnames = c()
for (ct in outorder)
outnames = c(outnames,sprintf("%s_rank_%s",c("EWCE","FUMA","CELLECT","sclinker","EPIC","Cepo"),ct))

outnames = outnames[1:113]

pdf(sprintf("Correlation_of_rank_per_celltype_%s_ordered.pdf",dataset_id))
cormatrix=cor(data_cor[,outnames],use="pairwise.complete.obs")
corrplot(cormatrix,tl.pos='n')
dev.off()

