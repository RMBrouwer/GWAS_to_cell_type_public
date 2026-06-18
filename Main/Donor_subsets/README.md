## Analyses to investigate the influence of donors  
**PART 1**: partitioned variance as in Emani et al., but now computed per cell type. The Emani paper claimed that variance attributed to cell type is larger than variance attributed to cell type. Here we ask the question how much variance can be explained by individual WITHIN cell type  
  
Testing whether the variance partition in the subset of healthy individuals in BrainSCOPE is similar to that containing patients - based on pseudobulk data  
Script that was used partitioned_variance_pseudobulk.R with output file variance_partition_full_healthy_sample.csv (Supplementary Table 4).   
Note: this data is not stored on Github, files are too large.
  
Created in Plots_variance_part.R  
Supplementary Figure 6: Violin_pseudobulk.pdf  
  
Next step: computing the partitioned variance per cell type - to do this we first created input data files that combine all individuals of all datasets for one specific cell type only. We use the script partitioned_variance_indiv2.R to do so.    
Data not stored, too large. Output of the variance partitioning is stored in files variance_partition_<cell_type>.csv  
  
Created in Plots_variance_part.R  
Figure 5A: Violin_indivual_variance_per_cell_type_high_expr_BrainSCOPE.pdf  
Figure 5B: overlap_individual_variance_genes.pdf                                                                                                              
Supplementary Figure 5A: Violin_indivual_variance_per_cell_type_all_expr_BrainSCOPE.pdf  
Supplementary Figure 5B: overlap_individual_variance_genes_all.pdf NOTE: forgot to save copy that sets a lower bound on the colour bar  
  
**PART 2**: subsetting the largest (healthy, N=53) in BrainSCOPE into subsets of 5 or 10 individuals  
Script to create subsets (NOTE: identical to the script for preprocessing stored here):    
/Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/Documentation/Preprocessing/scRNA/BrainSCOPE_CMC/create_subset_CMC.py  
Gene ranking output is stored here /Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/Documentation/Main/Gene_ranking_metrics/combined_output  
  
Created in overlap_figs_indivs_N5.R  
Supplementary Figure 7A: Consistency_of_filtering_N5.pdf  
Supplementary Figure 8A: Gene_ranking_correlations_between_subsets_coloured_per_metric_shape_by_subset_N5.pdf  
Created in overlap_figs_indivs_N10.R  
Supplementary Figure 7B: Consistency_of_filtering_N10.pdf  
Supplementary Figure 8B: Gene_ranking_correlations_between_subsets_coloured_per_metric_shape_by_subset_N10.pdf  
  
An analysis of cluster size - gene ranking correlations requires a count per subset; these were created in the script counts_subset_CMC.py  
Stored in avg_correlations_per_method_cluster_size_N5.txt (= Supplementary Table 6)  
  
Created in overlap_figs_indivs_N5.R  
Figure 6B: Gene_ranking_correlations_between_subsets_against_clustersize_all_methods_N5.pdf  
Supplementary Table 7A-F.   
  
**PART 3**: to investigate donors vs cluster size, downsample these subsets further to contain a limited number (if present) of cells per cell type  
Gene ranking output is stored here /Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/Documentation/Main/Gene_ranking_metrics/combined_output  
  
Subsets of the data in the subsetted data, downsampled to a fixed number of cells per cluster, in a random (Cr) or balanced (Cb) design + outputting a cluster count (needed in case there are not enough cells) in the script counts_subset_CMC_clustersize.py  
  
An analysis of N5 vs N10 for the different sample sizes and different sampling schemes  
Created in N5vsN10.R  
Supplementary Figure 10A-F: Violinplots_N5_vs_N10_<method>.pdf  
Supplementary Figure 11A-F: Gene_ranking_stability_per_method_<method>_N5N10.pdf  
Supplementary Figure 14A-F: Violinplots_N5_r_vs_b_<method>.pdf   
Supplementary Figure 15A-F: Violinplots_N10_r_vs_b_<method>.pdf  
  
Input of this script (avg_correlations_per_method_cluster_size_N5.txt / avg_correlations_per_method_cluster_size_N10.txt)  
was created using overlap_figs_indivs_N5_downsampling.R / overlap_figs_indivs_N10_downsampling.R  
