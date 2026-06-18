library(genio)
library(parallel)
library(data.table)
library(rjson)

cmdargs=commandArgs(trailingOnly=T)
trait=cmdargs[1]
dataset_id=cmdargs[2]
lvl=cmdargs[3]
configfile=cmdargs[4]

# set the paths to the reference data and plink
config=fromJSON(file = configfile)

procGWAS=config$procGWAS
scrna_path=config$scrna_path
tempfiles=config$tempfiles
epic_home=config$epic_home
results_dir=config$results_dir

source(sprintf("%s/scripts/EPIC_CTG_implementation.R",epic_home))

# load preprocessed GWAS files
prunein_gene_pval = readRDS(sprintf("%s/%s_prunein_gene_pval.rds",procGWAS,trait))
rare_gene_pval = readRDS(sprintf("%s/%s_rare_gene_pval.rds",procGWAS,trait))

# Reading the processed scRNA data files

scRNA.rpkm = read.csv(sprintf("%s/%s/%s.%s_rpkm.csv", scrna_path,dataset_id,dataset_id,lvl), header=T,row.names="Gene")
scRNA.loc = read.csv(sprintf("%s/%s/%s.%s_loc.csv", scrna_path,dataset_id,dataset_id,lvl), header=T)
# EPIC functions expect empty header for the locfile; we manually adjust that here
colnames(scRNA.loc) = c("V1","V2","V3","V4","V5","V6")
inter_dir <- file.path(tempfiles, trait, dataset_id)

# Compute gene level association tests and compute gene-gene correlations

pruneinObject <- get_gene_chisq(gene_pval = prunein_gene_pval,gene.loc=scRNA.loc, type = "POET", inter_dir = inter_dir)
prunein_POET_gene_pval <- pruneinObject$gene_POET_pval
prunein_gene_corr.mat <- pruneinObject$gene_corr.mat

if (!(file.exists(sprintf("%s/%s_plus_%s.%s_enrichment.rds",results_dir,trait,dataset_id,lvl))))
{
enrichment <- prioritize_relevance(gene_pval = prunein_POET_gene_pval, gene_corr.mat = prunein_gene_corr.mat, gene_expr = scRNA.rpkm, gene.loc = scRNA.loc, chrs = 1:22)
saveRDS(enrichment,sprintf("%s/%s_plus_%s.%s_enrichment.rds",results_dir,trait,dataset_id,lvl))
}

if (length(rare_gene_pval) > 10000)
{
if (!(file.exists(sprintf("%s/%s_plus_%s.%s_joint.enrichment.rds",results_dir,trait,dataset_id,lvl))))
{
combine_gene_pval = list()
for (chr in 1:22)
combine_gene_pval = c(combine_gene_pval,readRDS(sprintf("%s/%s/%s/%s/iPOET/%s_combined_gene_pval_%s.rds",tempfiles,trait,dataset_id,chr,trait,chr)))

# run joint chi-square test
combineObject <- get_gene_chisq(gene_pval = combine_gene_pval,gene.loc = scRNA.loc, type = "iPOET", inter_dir = inter_dir)
combine_POET_gene_pval <- combineObject$gene_POET_pval
combine_gene_corr.mat <- combineObject$gene_corr.mat

enrichment.joint = prioritize_relevance(gene_pval = combine_POET_gene_pval, gene_corr.mat = combine_gene_corr.mat, gene_expr = scRNA.rpkm, gene.loc = scRNA.loc, chrs = 1:22)
saveRDS(enrichment.joint,sprintf("%s/%s_plus_%s.%s_joint.enrichment.rds",results_dir,trait,dataset_id,lvl))
}
}


