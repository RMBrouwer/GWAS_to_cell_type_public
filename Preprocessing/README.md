# Origins of input data 

--- GWAS ---

- Alzheimer's disease (AD)
Wightman D et al. A genome-wide association study with 1,126,563 individuals identifies new risk loci for Alzheimer's disease.  Genet. 2021 Sep;53(9):1276-1282 
File (excluding 23andMe) PGCALZ2sumstatsExcluding23andMe.txt.gz downloaded from https://ctg.cncr.nl/software/summary_statistics on 14/01/2022

- Bipolar Disorder (BD)
O’Connell, K.S., Koromina, M., van der Veen, T. et al. Genomics yields biological and phenotypic insights into bipolar disorder. Nature 639, 968–975 (2025). https://doi.org/10.1038/s41586-024-08468-9
File bip2024_eur_no23andMe downloaded from https://www.med.unc.edu/pgc/download-results/ on 26/11/24

- Body Mass Index (BMI)
Yengo L Meta-analysis of genome-wide association studies for height and body mass index in ~700000 individuals of European ancestry, Human Molecular Genetics, Volume 27, Issue 20, 15 October 2018, Pages 3641-3649, https://doi.org/10.1093/hmg/ddy271. File Meta-analysis_Locke_et_al+UKBiobank_2018_UPDATED.txt downloaded from https://portals.broadinstitute.org/collaboration/giant/index.php/GIANT_consortium_data_files#BMI_and_Height_GIANT_and_UK_BioBank_Meta-analysis_Summary_Statistics on 14/01/2022

- Coronary Artery Disease (CAD)
Aragam, K.G., Jiang, T., Goel, A. et al. Discovery and systematic characterization of risk variants and genes for coronary artery disease in over a million participants. Nat Genet 54, 1803-1815 (2022). https://doi-org.vu-nl.idm.oclc.org/10.1038/s41588-022-01233-6. File GCST90132314_buildGRCh37.tsv downloaded from http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/ on 12/01/23

--- scRNA datasets ---

Analyses on Q1 are based on Allen Brain Human multiple cortical areas level 1, associated with Tasic et al. Shared and distinct transcriptomic cell types across neocortical areas. Nature, 563(7729), 72–78. https://doi.org/10.1038/s41586-018-0654-5. Downloaded on 28/06/2021 from https://portal.brain-map.org/atlases-and-data/rnaseq - smart-seq 2019. Preprocessing script ABA_human_mult_2019_level1_v3.py

Analyses on Q2 are based the dorsolateral prefrontal cortex subregion selected from Jorstad, et al. Transcriptomic cytoarchitecture reveals principles of human neocortex organization. Science 382((6667)). https://doi.org/10.1126/science.adf6812. Datafile obtained from snellius as preprocessed by Tanya Phung, documentation see here: https://github.com/tanyaphung/scrnaseq_viewer/blob/main/notes/16_Jorstad_2023_notes.md.

Analyses on Q3 are based on the BrainSCOPE data. For this part we use the brainSCOPE data associated with Emani et al., Single-cell genomics and regulatory networks for 388 human brains (2024). Science, 384(6698), eadi5199. https://doi.org/10.1126/science.adi5199. Individual level data (cases & controls, excluding the ROSMAP cohort) and pseudobulk data downloaded from https://brainscope.gersteinlab.org/output-sample-annotated-matrix.html; meta data downloaded from https://brainscope.gersteinlab.org/key_resource_files.html on 16/07/2024.  
Meta data is stored in PEC2_sample_metadata.txt. Full data (used in the partitioned variance analysis) not included due to size, CMC data is stored in snrna_expr_matrices/CMC. Preprocessing script is create_subsets_CMC.py which creates subsets of CMC data used to analyse Q3, Outcome 1 & Outcome 2.

--- preprocessing GWAS datasets ---

Several methods use MAGMA or LDSC based methods. We ran these analyses once for multiple GWAS, to ensure similar preprocessing. 

We ran ENSG protein coded genes - MAGMA version 1.10, no additional window around genes --multi option to compute p-values.   
For LDSC-methods, we preprocessed GWAS summary stats using the munge_sumstats.py function of LDSC.

--- preprocessing scRNA datasets --- 

Preprocessing of scRNA data to create uniform .h5ad files, creating count matrices in the h5ad structure with genes as variables and cells as observations. Cells are filtered on the number of genes > 200 and the mitochondrial gene count < 5%. Cell type clustering at the different levels need to be labeled "cell_type_level_X" to indicate clustering, and "keep_level_X" as a TRUE/FALSE variable to indicate whether cells need to be included. It is theoretically possible to store the filtered cells - because of historical reasons (at one point we also filtered on lowly expressed genes and these could differ per clustering level) there are different filtering variables per level, these need to be applied in followup analyses.
 


