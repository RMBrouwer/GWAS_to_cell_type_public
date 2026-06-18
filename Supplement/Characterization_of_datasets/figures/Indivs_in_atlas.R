# script to collect the relevant information (tissue(s), number of sc/snRNA samples, number of individuals, number of healthy individuals) from the HCA metatdata files (downloaded using get_metadata_HCA.py) script. 

library(readxl)
library(stringr)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(paletteer)
library(gridExtra)
setwd("~/Documents/projects/scRNA_to_cell_type_benchmark/Supplement/Characterisation_of_datasets")
lines <- readLines("HCA_selection/hca_IDs_and_filenames.txt")
data <- as.data.frame(do.call(rbind, strsplit(lines, ";")), stringsAsFactors = FALSE)
names(data) <- c("Project","meta_data_name","HCA_Project_id")

# remove all the datasets without metadata
data = data[which(data[,2] != " no meta data available "),]
# remove one item that contains visium data; RNAseq data is another entyr
data <- data[which(data[,2] != " schirmerSpatialMS_metadata_28-10-2024.xlsx "),]


data[,"GEO_accession"] = NA
data[,"PubMedID"] = NA

data[,"tissues"] = NA
data[,"samples"] = 0
data[,"individuals"] = 0
data[,"control_individuals"] = 0


data_per_tissue = data.frame(Project=character(),meta_data_name=character(),HCA_Project_id=character(),GEO_accession=character(),PubMedID=character(),samples=integer(),individuals=integer(),control_individuals=integer(),tissue=character())
p=1

for (j in 1:dim(data)[1])
{
	# get the GEO accession
	col_names <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])), sheet = "Project", n_max = 1, skip=3, col_names = FALSE,.name_repair = "unique_quiet")
	proj <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])),sheet="Project",col_names=F,skip=5,.name_repair = "unique_quiet")
	colnames(proj) = col_names
	if (sum(col_names[1,] == 'project.geo_series_accessions')==1)
		data[j,"GEO_accession"] = paste(proj[,'project.geo_series_accessions'],collapse="||")
	# get the PMID if existing
	col_names <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])), sheet = "Project - Publications", n_max = 1, skip=3, .name_repair = "unique_quiet", col_names = FALSE)
	projID <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])), sheet="Project - Publications",col_names=F,skip=5,.name_repair = "unique_quiet")
	colnames(projID) = col_names
	if (sum(col_names[1,] == 'project.publications.pmid')==1)
		data[j,"PubMedID"] = paste(projID[,'project.publications.pmid'],collapse="||")

		
	# determine the number of specimens (that are sc/snRNA sequencing?) and tissue
	col_names <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])), sheet = "Specimen from organism", n_max = 1, skip=3, col_names = FALSE,.name_repair = "unique_quiet")
	specimens <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])), sheet = "Specimen from organism", col_names=F,skip=5,.name_repair = "unique_quiet")
	colnames(specimens) = col_names
	specimens = specimens[which(specimens['specimen_from_organism.genus_species.text'] == "Homo sapiens"),]
	if ('specimen_from_organism.organ.ontology_label' %in% colnames(specimens)) {
		data[j,"tissues"] = paste(as.vector(t(unique(specimens[,'specimen_from_organism.organ.ontology_label']))),collapse="|")
	} else { 
		data[j,"tissues"] = paste(as.vector(t(unique(specimens[,'specimen_from_organism.organ.text']))),collapse="|") }
	data[j,"samples"] = dim(specimens)[1]

	# donor information
	col_names <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])), sheet = "Donor organism", n_max = 1, skip=3, col_names = FALSE,.name_repair = "unique_quiet")
	donor <- read_excel(sprintf("HCA_selection/metadata_files/%s",str_trim(data[j,2])),sheet="Donor organism",col_names=F,skip=5,.name_repair = "unique_quiet")
	colnames(donor) = col_names
	donor = donor[which(donor['donor_organism.genus_species.text'] == "Homo sapiens"),]	
	if ('donor_organism.diseases.ontology_label' %in% colnames(donor)) {
	# donor information, select on healthy/normal	
		donor_healthy = donor[which(donor['donor_organism.diseases.ontology_label'] == "normal"),]
	} else {
		donor_healthy = donor[which(donor['donor_organism.diseases.text'] == "healthy"),] }
	data[j,"individuals"] = dim(unique(donor[,'donor_organism.uuid']))[1]
	data[j,"control_individuals"] = dim(unique(donor_healthy[,'donor_organism.uuid']))[1]
	
	# get the numbers per tissue
	for (t in str_split(data[j,"tissues"],"\\|")[[1]])
	{
	if ('specimen_from_organism.organ.ontology_label' %in% colnames(specimens)) {
	specimens_per_tissue = specimens[specimens[,'specimen_from_organism.organ.ontology_label'] == t,] 
	} else {
	specimens_per_tissue = specimens[specimens[,'specimen_from_organism.organ.text'] == t,] 
	print(specimens[,'specimen_from_organism.organ.text'])}
	
	donor_per_tissue = merge(donor,specimens_per_tissue, by='donor_organism.uuid', all.x=F,all.y=F)	
	donor_healthy_per_tissue = merge(donor_healthy,specimens_per_tissue, by='donor_organism.uuid', all.x=F,all.y=F)
	data_per_tissue[p,] = c(data[j,1:5],dim(specimens_per_tissue)[1],length(unique(donor_per_tissue[,'donor_organism.uuid'])),length(unique(donor_healthy_per_tissue[,'donor_organism.uuid'])),t)
	p=p+1
	}
	
}

# clean up tissue names - some are from text but essentially the same as the organism ontology
data_per_tissue[,"tissue"] <- gsub("Adipose tissue","adipose tissue",data_per_tissue[,"tissue"] )
data_per_tissue[,"tissue"] <- gsub("Embryo","embryo",data_per_tissue[,"tissue"] )
data_per_tissue[,"tissue"] <- gsub("Breast","breast",data_per_tissue[,"tissue"] )
 
# plot the number of samples, individuals and control individuals, separately for blood and other tissues - outlying values are from blood	

blood_idx = grep("blood",data_per_tissue[,"tissue"])
nonblood_idx = grep("blood",data_per_tissue[,"tissue"],invert=T)
N_blood = dim(data_per_tissue[blood_idx,])[1]
N_nonblood = dim(data_per_tissue[nonblood_idx,])[1]
N_total = dim(data_per_tissue)[1]

# subset to datasets containing healthy controls (somewhat less)
data_c = data_per_tissue[which(data_per_tissue[,"control_individuals"] > 0),]
hc_blood_idx = grep("blood",data_c[,"tissue"])
hc_nonblood_idx = grep("blood",data_c[,"tissue"],invert=T)
hcN_blood = dim(data_c[hc_blood_idx,])[1]
hcN_nonblood = dim(data_c[hc_nonblood_idx,])[1]

# checking there are no empty records
sprintf("minimum number of samples: %s",min(data[,"samples"]))
sprintf("mean number of samples: %s",mean(data[,"samples"]))
sprintf("mean number of individuals: %s, N = %s", mean(data_per_tissue[,"individuals"]),N_total)
sprintf("mean number of control individuals: %s, N = %s", mean(data_c[,"control_individuals"]),N_total)

sprintf("median number of samples for blood: %s, N = %s", median(data_per_tissue[blood_idx,"samples"]),N_blood)
sprintf("median number of samples for non-blood: %s, N = %s", median(data_per_tissue[nonblood_idx,"samples"]),N_nonblood)
sprintf("median number of individuals for blood: %s, N = %s", median(data_per_tissue[blood_idx,"individuals"]),N_blood)
sprintf("median number of individuals for non-blood: %s, N = %s", median(data_per_tissue[nonblood_idx,"individuals"]),N_nonblood)
# for control individuals, remove datasets that do not contain any healthy controls
sprintf("median number of control individuals for blood: %s, N = %s", median(data_c[hc_blood_idx,"control_individuals"]),hcN_blood)
sprintf("median number of control individuals for non-blood: %s, N = %s", median(data_c[hc_nonblood_idx,"control_individuals"]),hcN_nonblood)

# does not really seem to make a difference for the median: we compute these numbers for all tissues combined (but maybe plot separately)
sprintf("median number of samples: %s",median(data[,"samples"]))
sprintf("median number of individuals: %s, N = %s", median(data_per_tissue[,"individuals"]),N_total)
sprintf("median number of control individuals: %s, N = %s", median(data_c[,"control_individuals"]),N_total)

ordered_rows = order(data[,"individuals"], decreasing = T)
control_individuals = data.frame(cbind(seq(1,dim(data)[1],1),data[ordered_rows,c("control_individuals")],rep(2,dim(data)[1])))
individuals_plus = data.frame(cbind(seq(1,dim(data)[1],1),data[ordered_rows,c("individuals")]-data[ordered_rows,c("control_individuals")],rep(1,dim(data)[1])))
samples_plus = data.frame(cbind(seq(1,dim(data)[1],1),data[ordered_rows,c("samples")]-data[ordered_rows,c("individuals")],rep(1,dim(data)[1])))

pdf("Number_of_individuals_in_atlas.pdf")
{
names(individuals_plus) <- c("Project","no","subset")
names(control_individuals) <- c("Project","no","subset")
data2 <- rbind(individuals_plus,control_individuals)
names(data2) <- c("Project","no","subset")
data2[,"subset"] = as.factor(data2[,"subset"])
ggplot(data2,aes(fill=subset,y=no,x=Project)) + geom_bar(position="stack",stat="identity")

out = as.data.frame(sort(table(data_per_tissue[,"tissue"])))
names(out) = c("tissue","datasets")
p1 <- ggplot(out[91:dim(out)[1],], aes(x=tissue, y=datasets) ) +
    geom_segment( aes(x=tissue ,xend=tissue, y=0, yend=datasets), color="grey") +
    geom_point(size=3, color="#003DA5FF") +
    coord_flip() +
    theme_classic()
    theme(
      panel.grid.minor.y = element_blank(),
      panel.grid.major.y = element_blank(),
      legend.position="none"
    ) +
    xlab("")

# get this plot for a subset of the tissues
tissue = "lung"
data_per_tissue_sub = data_per_tissue[which(data_per_tissue[,"tissue"] == tissue),]
ordered_rows2 = order(data_per_tissue_sub[,"control_individuals"], decreasing = T)
control_individuals = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(2,dim(data_per_tissue_sub)[1])))
individuals_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("individuals")]-data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(1,dim(data_per_tissue_sub)[1])))
samples_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("samples")]-data_per_tissue_sub[ordered_rows2,c("individuals")],rep(1,dim(data_per_tissue_sub)[1])))

names(individuals_plus) <- c("Project","no","subset")
names(control_individuals) <- c("Project","no","subset")
data3 <- rbind(individuals_plus,control_individuals)
names(data3) <- c("Project","no","subset")
data3[,"subset"] = as.factor(data3[,"subset"])

plung <- ggplot(data3,aes(fill=subset,y=no,x=Project)) + geom_bar(position="stack",stat="identity") + labs(title = sprintf("%s datasets",tissue), x="", y="number of individuals") + scale_fill_paletteer_d("ggsci::alternating_igv",labels=c("patient","healthy"),name="") + theme_classic() + theme(legend.position="none")


tissue = "blood"
data_per_tissue_sub = data_per_tissue[which(data_per_tissue[,"tissue"] == tissue),]
ordered_rows2 = order(data_per_tissue_sub[,"control_individuals"], decreasing = T)
control_individuals = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(2,dim(data_per_tissue_sub)[1])))
individuals_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("individuals")]-data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(1,dim(data_per_tissue_sub)[1])))
samples_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("samples")]-data_per_tissue_sub[ordered_rows2,c("individuals")],rep(1,dim(data_per_tissue_sub)[1])))

names(individuals_plus) <- c("Project","no","subset")
names(control_individuals) <- c("Project","no","subset")
data3 <- rbind(individuals_plus,control_individuals)
names(data3) <- c("Project","no","subset")
data3[,"subset"] = as.factor(data3[,"subset"])

pblood <- ggplot(data3,aes(fill=subset,y=no,x=Project)) + geom_bar(position="stack",stat="identity") + labs(title = sprintf("%s datasets",tissue), x="", y="number of individuals") + scale_fill_paletteer_d("ggsci::alternating_igv",labels=c("patient","healthy"),name="") + theme_classic() + theme(legend.position=c(0.85,1))

tissue = "skin"
data_per_tissue_sub = data_per_tissue[grep(tissue,data_per_tissue[,"tissue"]),]
ordered_rows2 = order(data_per_tissue_sub[,"control_individuals"], decreasing = T)
control_individuals = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(2,dim(data_per_tissue_sub)[1])))
individuals_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("individuals")]-data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(1,dim(data_per_tissue_sub)[1])))
samples_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("samples")]-data_per_tissue_sub[ordered_rows2,c("individuals")],rep(1,dim(data_per_tissue_sub)[1])))

names(individuals_plus) <- c("Project","no","subset")
names(control_individuals) <- c("Project","no","subset")
data3 <- rbind(individuals_plus,control_individuals)
names(data3) <- c("Project","no","subset")
data3[,"subset"] = as.factor(data3[,"subset"])

pskin <- ggplot(data3,aes(fill=subset,y=no,x=Project)) + geom_bar(position="stack",stat="identity") + labs(title = sprintf("%s datasets",tissue), x="", y="number of individuals") + scale_fill_paletteer_d("ggsci::alternating_igv",labels=c("patient","healthy"),name="") + theme_classic() + theme(legend.position="none")


grid.arrange(p1,plung,pblood,pskin,nrow=2)
}
dev.off()

pdf("Number_of_individuals_in_atlas_brain.pdf")
tissue = "brain"
data_per_tissue_sub = data_per_tissue[which(data_per_tissue[,"tissue"] == tissue),]
ordered_rows2 = order(data_per_tissue_sub[,"control_individuals"], decreasing = T)
control_individuals = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(2,dim(data_per_tissue_sub)[1])))
individuals_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("individuals")]-data_per_tissue_sub[ordered_rows2,c("control_individuals")],rep(1,dim(data_per_tissue_sub)[1])))
samples_plus = data.frame(cbind(seq(1,dim(data_per_tissue_sub)[1],1),data_per_tissue_sub[ordered_rows2,c("samples")]-data_per_tissue_sub[ordered_rows2,c("individuals")],rep(1,dim(data_per_tissue_sub)[1])))

names(individuals_plus) <- c("Project","no","subset")
names(control_individuals) <- c("Project","no","subset")
data3 <- rbind(individuals_plus,control_individuals)
names(data3) <- c("Project","no","subset")
data3[,"subset"] = as.factor(data3[,"subset"])

ggplot(data3,aes(fill=subset,y=no,x=Project)) + geom_bar(position="stack",stat="identity") + labs(title = sprintf("%s datasets",tissue), x="", y="number of individuals") + scale_fill_paletteer_d("ggsci::alternating_igv",labels=c("patient","healthy"),name="") + theme_classic()



dev.off()
