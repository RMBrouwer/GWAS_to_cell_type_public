
cmdargs=commandArgs(trailingOnly=T)
infile="Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt"
trait=cmdargs[1]
input_GWAS_dir=cmdargs[2]
reformatted_dir=cmdargs[3]
ref_dir=cmdargs[4]

data=read.table(sprintf("%s/%s",input_GWAS_dir,infile),header=T)
#rename variables
colnames(data)[which(colnames(data)=="SNP")] = "rsid"
colnames(data)[which(colnames(data)=="BETA")] = "beta"
colnames(data)[which(colnames(data)=="SE")] = "se"
colnames(data)[which(colnames(data)=="CHR")] = "chr"
colnames(data)[which(colnames(data)=="POS")] = "pos"
colnames(data)[which(colnames(data)=="Tested_Allele")] = "A1"
colnames(data)[which(colnames(data)=="Other_Allele")] = "A2"

# We need to add MAF and N (based on the documentation) 
data[,"MAF"] = pmin(data[,"Freq_Tested_Allele_in_HRS"], 1-data[,"Freq_Tested_Allele_in_HRS"])

write.table(data[,c("chr","pos","rsid","A1","A2","beta","se","P","MAF","N")],sprintf("%s/%s_reformatted",reformatted_dir,trait),row.names=F,quote=F,col.names=T)
