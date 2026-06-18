
cmdargs=commandArgs(trailingOnly=T)
infile="PGCALZ2ExcludingUKBand23andME_METALInverseVariance_MetaAnalysis.txt"
trait=cmdargs[1]
input_GWAS_dir=cmdargs[2]
reformatted_dir=cmdargs[3]
ref_dir=cmdargs[4]

fdata=read.table(sprintf("%s/%s",input_GWAS_dir,infile),header=T)
data_ref=read.table(sprintf("%s/g1000_eur.bim",ref_dir),header=F)
names(data_ref) <- c("chromosome","rsid","None","base_pair_location","a1","a2")

data <- merge(fdata,data_ref,by=c("chromosome","base_pair_location"),all.x=F,all.y=F)

keep <- which((toupper(as.character(data$effect_allele)) == as.character(data$a1) & toupper(as.character(data$other_allele)) == as.character(data$a2)) | (toupper(as.character(data$effect_allele)) == as.character(data$a2) & toupper(as.character(data$other_allele)) == as.character(data$a1)))
data <- data[keep,]

keep2 <- which(data$chromosome != 19 | (data$chromosome == 19 & (data$base_pair_location < 45384477 | data$base_pair_location > 45432606)))
print(length(keep2))

data <- data[keep2,]

#rename variables
colnames(data)[which(colnames(data)=="standard_error")] = "se"
colnames(data)[which(colnames(data)=="chromosome")] = "chr"
colnames(data)[which(colnames(data)=="base_pair_location")] = "pos"
colnames(data)[which(colnames(data)=="effect_allele")] = "A1"
colnames(data)[which(colnames(data)=="other_allele")] = "A2"
colnames(data)[which(colnames(data)=="Neffective")] = "N"
colnames(data)[which(colnames(data)=="p_value")] = "P"

# We need to add MAF and N (based on the documentation) 
data[,"MAF"] = pmin(data[,"effect_allele_frequency"], 1-data[,"effect_allele_frequency"])

write.table(data[,c("chr","pos","rsid","A1","A2","beta","se","P","MAF","N")],sprintf("%s/%s_reformatted",reformatted_dir,trait),row.names=F,quote=F,col.names=T)
