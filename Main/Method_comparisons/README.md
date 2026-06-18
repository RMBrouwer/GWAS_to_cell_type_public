# Post-computation analysis and figures for the methods comparisons  
Full outcomes of methods for the four GWAS, various methods, and various scRNA inputs.

Description of directories

* _output_per_method_  
output files for the various methods and various analyses - description of how this output was created can be found in the "methods" directory

* _scripts_   
contains the scripts to collect all the relevant information from the output on snellius.  
NOTE: the directory structure of output stored here is a bit different, we cannot use this script directory to grab the output

* _combined_output_  
the output combined per scRNA subset, used as input to create figures

* _figures_  
scripts and figures

NOTE: This figure (and others in the manuscript) use a hacked version of corrplot that allows for circle size and circle color to represent two different things. Script here
corrplot_hack.R

Figure to create the main comparison on the ABA 2019 data:  
From _all_method_summarize.R_  
Figure 3: Figure_method_comparison_<GWAS>_reordered.pdf  
Supplementary Table 2: combined_pvals_ABA.txt contains p-values underlying this figure

From _Method_outcomes_resolution.R_  
Figures to show the effect of dataset manipulation - used to create Supplementary Figure 4 with a lot of manual intervention for cropping labels etc.  
cell_type_resolution_<GWAS>_data_level_1_no_<broad_ct>.pdf   
cell_type_resolution_<GWAS>_data_level_1_<broad_ct>_level_2.pdf  
cell_type_resolution_<GWAS>_data_level_2.pdf

Figure to show the consistency across different subsets of individuals  
From _all_method_summarize_repeated_N5.R_  
Figure 6C: All_subsets_method_comparison_N5_<GWAS>.pdf

From _all_method_summarize_repeated_N10.R_  
Supplementary Figure 9: All_subsets_method_comparison_N10_<GWAS>.pdf
