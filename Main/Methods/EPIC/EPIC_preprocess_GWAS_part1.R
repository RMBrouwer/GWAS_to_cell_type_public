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
plink_path=config$plink_path
procGWAS=config$procGWAS
epic_home=config$epic_home

source(sprintf("%s/scripts/EPIC_CTG_implementation.R",epic_home))

gwas_file=sprintf("%s/%s_reformatted",gwas_reformatted_dir,trait)

# formatting of GWAS (QC; step 2.1)
gwas = read.table(gwas_file,header=T)
gwas.formatted <- format_gwas(gwas, bfile_path, plink_path)

saveRDS(gwas.formatted,sprintf("%s/%s_gwas.formatted.rds",procGWAS,trait))

quit()
