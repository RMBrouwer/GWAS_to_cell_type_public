library(genio)
library(parallel)
library(data.table)
library(rjson)

cmdargs=commandArgs(trailingOnly=T)
trait=cmdargs[1]
dataset_id=cmdargs[2]
chr=cmdargs[3]
level=cmdargs[4]
configfile=cmdargs[5]

# set the paths to the reference data and plink
config=fromJSON(file = configfile)

procGWAS=config$procGWAS
scrna_path=config$scrna_path
tempfiles=config$tempfiles
bfile_path_chr=config$bfile_path_chr
epic_home=config$epic_home

source(sprintf("%s/scripts/EPIC_CTG_implementation.R",epic_home))

# Reading all the saved files from the preprocessed GWAS

# load preprocessed GWAS files
prunein_gene_pval = readRDS(sprintf("%s/%s_prunein_gene_pval.rds",procGWAS,trait))
rare_gene_pval = readRDS(sprintf("%s/%s_rare_gene_pval.rds",procGWAS,trait)) 

# Reading the processed scRNA data file (this one is the same for all levels, we only need to run this once!)

scRNA.loc = read.csv(sprintf("%s/%s/%s.%s_loc.csv", scrna_path,dataset_id,dataset_id,"level_1"), header=T)

# calculate_POET_sw below expects empty header for the locfile; we manually adjust that here
colnames(scRNA.loc) = c("V1","V2","V3","V4","V5","V6")

inter_dir <- file.path(tempfiles,trait,dataset_id,chr)

# Reading the reference data per chromosome
# Compute LD correlation matrices

file_bed_chr <- file.path(bfile_path_chr, sprintf("g1000_eur_chr%s.bed",chr))
file_bim_chr <- file.path(bfile_path_chr, sprintf("g1000_eur_chr%s.bim",chr))
file_fam_chr <- file.path(bfile_path_chr, sprintf("g1000_eur_chr%s.fam",chr))

bim_chr <- read_bim(file_bim_chr)
fam_chr <- read_fam(file_fam_chr)
X_ref <- read_bed(file_bed_chr, bim_chr$id, fam_chr$id)

X_ref <- X_ref[match(bim_chr$id, rownames(X_ref)),]
calculate_POET_sw(genotype = X_ref, gene_pval = prunein_gene_pval, gene.loc = scRNA.loc, chr = chr, type = "POET", inter_dir = inter_dir)


if (length(rare_gene_pval) > 10000)
{
# since X_ref only contains genotypes for one chromosome, we need to filter the rare_gene_pval to contain only genes on that chromosome, otherwise the program will crash
rare_gene_pval_chr = rare_gene_pval[which(names(rare_gene_pval) %in% scRNA.loc[which(scRNA.loc[,2]==chr),1])]

if (length(rare_gene_pval_chr) > 0)
{
# if there are no rare variants on this chromosome the program will crash, test for that first - in this case, we just use the common variants (function combine_gene_pval only adds rare variants)
rare_gene_pval_chr <- get_burden(genotype = X_ref, gene_pval = rare_gene_pval_chr)
combine_gene_pval <- get_combined(prunein_gene_pval = prunein_gene_pval, rare_gene_pval = rare_gene_pval_chr)
X_super <- construct_X_super(genotype = X_ref, rare_gene_pval = rare_gene_pval_chr)
combine_gene_pval <- combine_gene_pval[which(names(combine_gene_pval) %in% scRNA.loc[which(scRNA.loc[,2]==chr),1])]
calculate_POET_sw(genotype = X_ref, gene_pval = combine_gene_pval, gene.loc = scRNA.loc, chr = chr, type = "iPOET", X_super = X_super, inter_dir = inter_dir)
# Saving combined pval only for this chromosome for further use
saveRDS(combine_gene_pval,sprintf("%s/%s/%s/%s/iPOET/%s_combined_gene_pval_%s.rds",tempfiles,trait,dataset_id,chr,trait,chr))
}
}

