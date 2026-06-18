cmdargs=commandArgs(trailingOnly=T)
infile="bip2024_eur_no23andMe"
trait=cmdargs[1]
input_GWAS_dir=cmdargs[2]
reformatted_dir=cmdargs[3]
ref_dir=cmdargs[4] # do not use, but included for consistency

data=read.table(sprintf("%s/%s",input_GWAS_dir,infile),header=T)

# rename variables
colnames(data)[which(colnames(data)=="CHR")] = "chr"
colnames(data)[which(colnames(data)=="BP")] = "pos"
colnames(data)[which(colnames(data)=="SNP")] = "rsid"


colnames(data)[which(colnames(data)=="BETA")] = "beta"
colnames(data)[which(colnames(data)=="SE")] = "se"

# We need MAF his as a weighted sum of frequencies of the cases and controls
data[,"MAF"] = pmin(data[,"HRC_FRQ_A1"], 1-data[,"HRC_FRQ_A1"])
data[,"N"] = 2*data[,"Neff_half"]
data[,"beta"] = log(data[,"OR"])
write.table(data[,c("chr","pos","rsid","A1","A2","beta","se","P","MAF","N")],sprintf("%s/%s_reformatted",reformatted_dir,trait),row.names=F,quote=F,col.names=T)
