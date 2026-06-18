library(data.table)
library(R.utils)

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(data.table))

# Rachel Brouwer 31/3/23, fixed a bug in the input parameter help; added an option to include a reference dir and scripts dir
option_list <- list(
  make_option("--genescore_dir", type="character", default=NULL, help="Directory where you have sclinker genescore files"),
  make_option("--bed_dir", type="character",default=NULL, help="Output directory with the gene program files"), 
  make_option("--annot_name", type="character", default=NULL, help="Name of the input prefix"),
  make_option("--enhancer", type="character", default="BLD", help="Tissue for which enhancer-gene link is considered"),
  make_option("--reference_dir", type="character", default=NULL, help="Path to reference data"),
  make_option("--scripts_dir", type="character", default=NULL, help="Path to scripts directory where all_bedgraph_methods.R is stored"),
  make_option("--level", type="character", default="level_1", help="Level of annotation of celltypes")
  )

opt <- parse_args(OptionParser(option_list=option_list))
dput(opt)

genescore_dir <- opt$genescore_dir
bed_dir <- opt$bed_dir
annot_name <- opt$annot_name
lvl <- opt$level
enhancer_tissue <- opt$enhancer
reference_dir <- opt$reference_dir
scripts_dir <- opt$scripts_dir

score_file = paste0(genescore_dir, "/", annot_name, ".txt")
# Rachel Brouwer 31/3/23, updated to match our input format
gene_scores = read.delim(score_file, header=F, sep=" ")

if(!dir.exists(paste0(bed_dir, "/", annot_name))){
  dir.create(paste0(bed_dir, "/", annot_name))
}

source(sprintf("%s/all_bedgraph_methods.R",scripts_dir))

scores = gene_scores[,2]
names(scores) = gene_scores[,1]


out = ABC_Road_bedgraph_calc(scores,
                             output_cell = paste0(bed_dir, "/", annot_name),
                             tissuename = enhancer_tissue,
                             output_bed = paste0("ABC_Road_", enhancer_tissue, ".bed"), 
			     reference_dir = reference_dir)

# Rachel Brouwer 31/3/23: added a flexible path to reference data
# these files we do not use so comment out
#df = read.table(sprintf("%s/Gene_100kb.txt",reference_dir), header=T)
#df[which(df[,2] < 0), 2] = 0
#score = gene_scores[match(df$gene, gene_scores[,1]), 2]
#score[is.na(score)] = 0

#temp = cbind.data.frame(df[,1:3], score)
#temp2 = temp[which(temp$score != 0),]
#write.table(temp2, file = paste0(bed_dir, "/", annot_name, "/", "100kb.bed"),
#            quote=F, sep = "\t", row.names=F, col.names=F)


