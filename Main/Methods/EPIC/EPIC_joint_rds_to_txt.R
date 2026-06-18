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

epic_home=config$epic_home
results_dir=config$results_dir

outjoint=readRDS(sprintf("%s/%s_plus_%s.%s_joint.enrichment.rds",results_dir,trait,dataset_id,lvl))
write.table(outjoint,sprintf("%s/%s_plus_%s.%s_joint.enrichment.txt",results_dir,trait,dataset_id,lvl),col.names=F,row.names=T,quote=F)
