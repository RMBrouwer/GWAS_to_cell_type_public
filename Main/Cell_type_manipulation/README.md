# Analysis to investigate the influence of resolution and sub-clustering choices  

This directory contains analyses of gene selection / gene ranking / (outcomes of methods too?) when datasets are considered at different resolutions. To this end we need a dataset with cell type clustering at various levels, with reasonable subsetting. I chose 322_Jorstad2023_DFC_Human_2023_10x.h5ad for this, because it has 3 levels of cell types (very crude to very fine resolution) and each cluster has a reasonable amount of cells (> 13570,173,51 at level 1,2,3 respectively). This is a subset of a much larger dataset. For convenience, I chose to include the dorsolateral prefrontal cortex only - one of the conclusions in the paper above is that the cell types are consistent across different brain regions.    
  
Two types of manipulations:   
a) leave-one-out (LOO) on the broad (3-subtypes) clustering level   
b) broad level for two broad types, level-2 (more fine-grained level) of one of the broad types.  
  
Description of directories  
  
_scripts_manipulation_  
Script that creates the manipulated sets LOclusterO.py  
  
_figures_  
contains figures and scripts to create figures  
  
Created in overlap_figs_LOO.R  
Supplementary Figure 3A-C:  
Gene_ranking_overlap_for_manipulation_of_excitatory_cluster.pdf  
Gene_ranking_overlap_for_manipulation_of_inhibitory_cluster.pdf   
Gene_ranking_overlap_for_manipulation_of_non_neuronal_cluster.pdf   
This script also spits out the information used to create Figure 4 and Supplementary Figure 2 - the figures themselves were manually created in powerpoint.   
  
The gene ranking output (computed on snellius, see Gene_ranking_metrics/README for details)   
/Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/Documentation/Main/Gene_ranking_metrics/combined_output  
  
  
  
  
   
