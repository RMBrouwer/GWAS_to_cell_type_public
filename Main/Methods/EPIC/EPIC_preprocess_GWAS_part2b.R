library(parallel)
library(data.table)
library(glue)
library(rjson)

cmdargs=commandArgs(trailingOnly=T)
trait=cmdargs[1]
configfile=cmdargs[2]

# set the paths to the reference data and plink
config=fromJSON(file = configfile)
gwas_reformatted_dir=config$gwas_reformatted
bfile_path=config$bfile_path
bfile_path_chr=config$bfile_path_chr
plink_path=config$plink_path
procGWAS=config$procGWAS
epic_home=config$epic_home
tempfiles=config$tempfiles
out_dir=config$out_dir
anno_path=config$anno_path

source(sprintf("%s/scripts/EPIC_CTG_implementation.R",epic_home))

#gwas.formatted <- readRDS(sprintf("%s/%s_gwas.formatted.rds",procGWAS,trait))

# Mapping SNP to gene (step 2.2)
#snp_to_gene <- map_snp_to_gene(gwas = gwas.formatted, anno_path=anno_path)

# Splitting into common and rare variants
#snp_division_obj <- divide_common_rare(gwas = gwas.formatted, snp_to_gene = snp_to_gene)
#common_snp_to_gene <- snp_division_obj$common_snp_to_gene
#rare_snp_to_gene <- snp_division_obj$rare_snp_to_gene

# Select SNPs per gene to include based on pruned results of reference data (step 2.3)
load(sprintf("%s/temp_%s.Rdata",epic_home,trait))
MAF <- 0.01
prunein_dir <- file.path(out_dir, "prunein", MAF)
prunein_snp_to_gene <- LD_pruning(common_snp_to_gene, prunein_dir, anno_path)

# Second pruning (step 2.4)
prunein_dir <- file.path(tempfiles, paste0("prunein2", "_", trait), MAF)

#for (chr in 1:22)
#{
#prunein_qc_snp_to_gene.chr <- second_pruning(prunein_snp_to_gene, MAF, plink_path, bfile_path_chr, chr, prunein_dir,anno_path)
#save(prunein_qc_snp_to_gene.chr, file = file.path(tempfiles, paste0(trait, "_prunein_", MAF, "_chr", chr, "_QC.rda"))) }

# Merge: after we are done with chromosomes 1-22
prunein_qc_snp_to_gene <- NULL
for (chr in 1:22) {
  load(file.path(tempfiles, paste0(trait, "_prunein_", MAF, "_chr", chr, "_QC.rda")))
  prunein_qc_snp_to_gene <- c(prunein_qc_snp_to_gene, prunein_qc_snp_to_gene.chr)
}

prunein_gene_pval <- read_in(gwas = gwas.formatted, snp_to_gene = prunein_qc_snp_to_gene)
rare_gene_pval <- read_in(gwas = gwas.formatted, snp_to_gene = rare_snp_to_gene)

saveRDS(prunein_gene_pval,sprintf("%s/%s_prunein_gene_pval.rds",procGWAS,trait))
saveRDS(rare_gene_pval,sprintf("%s/%s_rare_gene_pval.rds",procGWAS,trait))

