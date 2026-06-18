# Gene_ranking

This directory computes scripts to create a ranking of genes per cell type based on several GWAS-to-cell type methods. 
The ultimate goal is to compare this ranking (or subsequent significant cell types) amongst different cell type methods / cell type resolutions / subsets of individuals in input data (Q1/Q2/Q3, Outcome 2)

Output to rank: 
- FUMA: mean expression after taking out the average expression taken from gene_ranking/FUMA_cell_typing/{id}/{lvl}/means_cell_log_counts_pM.tsv [genes (rows) by cell type (cols - including average) file, space delimited]  
- EWCE: specificity taken from gene_ranking/ewce/{id}.{lvl}_spec_ewce_linear.tsv [genes (rows) by cell type (cols) file, space delimited]  
- CELLECT: average specificity taken from gene_ranking/cellex/{id}.{lvl}.esmu.csv.gz [genes (rows) by cell type (cols) file, comma delimited]  
- sclinker: "genescores" (i.e. rescaled log-fold changes) taken from gene_ranking/sclinker/{id}.{lvl}_genescores.csv [genes (rows) by cell type (cols) file, comma delimited]  
- EPIC: mean expression (log of mean instead of mean of log!) taken from gene_ranking/epic/{id}.{lvl}_rpkm.csv, top 8000 only; [genes (rows) by cell type (cols - including average) file, comma delimited]  
- Cepo: "weighted ranks of percentage of zeros and the ranking of (mean-corrected) variance taking from gene_ranking/cepo/{id}.{lvl}_cepo_filtered.tsv [genes (rows) by cell type (cols) file, space delimited]

Note: other methods are less clear because they use GWAS findings to select or prioritize genes

Description of directories: 

* _scripts_metrics_  
Scripts to compute the metrics and a snakemake script that computes these metrics for each of the methods and requested snRNA datasets  
Output of these scripts not stored due to size reasons; Subsequent output of all rankings not included due to size reasons.

* _scripts_ranking_  
Scripts to compute a gene ranking based on the metrics (including additional steps - e.g. covarying for average gene expression when appropriate, to mimic the ranking used in the GWAS to cell type methods) and to combine all output for the different metrics and datasets  
Output: all_metrics_1_Allen_MCA_Human_2019_level_2.csv used in Supplementary Table 1

* _figures_  
Scripts to create figures from the gene_ranking data.   
NOTE: more figures are created for visuals checks than used in the paper - for figures created for the paper we listed the script that was used to make it and the output file.   
created in overlap_figs.R - results for Q1  
Figure 2: Correlation_of_rank_per_celltype_1_Allen_MCA_human_2019_ordered.pdf  
Supplementary Figure 1A: Upset_all_celltypes_1_Allen_MCA_human_2019.pdf  
Supplementary Figure 1B: Average_correlation_of_rank_pairwise_genes_1_Allen_MCA_human_2019.pdf  
Supplementary Figure 1C: Correlation_of_rank_per_celltype_1_Allen_MCA_human_2019.pdf

NOTE: scripts/results/figures created for the other gene ranking comparisons and tests can be found in Cell_type_manipulation (Q2) or Donor_subsets (Q3)

