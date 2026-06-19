Documentation and scripts associated with
### "GWAS-based cell type prioritization at high clustering granularity under limited sample sizes" 

Rachel Brouwer (r.m2.brouwer@vu.nl), 18-06-2026

_Disclaimer_: scripts in this directory are provided for transparency reasons only. Within this project we implemented several methods in different programming language and streamlined using conda environments and snakemake pipelines. The individual methods were adapted to match the settings and resources of our cluster (snellius.surf.nl) and are likely not plug-and-play on other systems. 

---------------

The GWAS to cell type project roughly consists of three research questions that are using two different outcome measures.

Outcome 1: GWAS to cell type prioritization - the outcome of GWAS to cell type methods using p-values and ranking of cell types for comparison.

--- included methods ---

* EWCE specificity + LDSC
* EWCE specificity + MAGMA gene property
* EWCE specificity + MAGMA top 10% 
* FUMA celltyping 
* CELLECT + MAGMA 
* CELLECT + LDSC
* sclinker
* scGWAS 
* scDRS
* EPIC common variants
* EPIC common + rare variants
* Cepo + LDSC  

Outcome 2: For a subset of methods for which explicit gene ranking per cell type is created, gene ranking correlations (across methods within cell type, across cell types within method, across different scRNA input within method and cell type.

--- included metrics ---

* EWCE specificity
* FUMA celltyping
* CELLEX (metric used in CELLECT)
* sclinker
* EPIC
* Cepo

**Research questions overview**

Q1: What is the difference between GWAS to cell type methods using the same input?   
Q1 - Outcome 1 : Using the same GWAS sumstats and the same scRNA seq dataset, do GWAS to cell type methods prioritize the same cell types?  
Q1 - Outcome 2 : Using the same scRNA seq dataset, what is the coherence between the gene ranking metrics within and between cell types?

Given that methodology and gene ranking metric both influence the final outcome, the next questions are answered separately for the different methods and metrics

Q2: How does the constition of the scRNA dataset influence the outcome? Cell type presence and level of resolution. These analyses are formalised using two types of manipulation on existing cell type clustering, A) removal of a cell type, B) subclustering of one of the cell types, compare this with provided levels of clustering.  
Q2 - Outcome 1 : Using the same GWAS sumstats, what is the influence of broad vs fine grained cell typing on cell type prioritization?  
Q2 - Outcome 2 : For different resolutions of the dataset and/or different manipulations, how does gene ranking compare? 

Q3: Do donor characteristics matter? Given the low number of donors and the existence of eQTLs; does this influence our gene ranking and/or cell type prioritization?   
Q3 - Preliminary - establish that the median number of donors is low.  
Q3 - Outcome 0 : Perform partitioning of variance within cell type to estimate the variance explained by donor (per gene)  
Q3 - Outcome 1 : Investigate outcomes of GWAS to cell type methods using subsets of donors contributing to the same dataset  
Q3 - Outcome 2 : Investigate overlap in gene ranking for subsets of donors contributing to the same dataset

-----------------

**Directories and content:**  
NOTE: these directories contain scripts and final output - intermediate files are too large to store. 

_Preprocessing_  
Description of input (sources)  
Scripts and instructions to preprocess GWAS data and scRNA data

_Main - main analyses containing the scripts and results for the main research questions described above_
* _Gene_ranking_   
Scripts to compute gene ranking metrics and combine output for rankings to be compared (snellius).  
These scripts are used in Q1 - Outcome 2, Q2 - Outcome 2 and Q3 - Outcome 2  

* _Methods_  
Scripts to compute the GWAS - to - cell type analyses
These scripts are used in Q1 - Outcome 1, Q2 - Outcome 1 and Q3 - Outcome 1
* _Method_comparison_    
Scripts to combine results of methods and/or gene ranking metrics for Q1
Scripts, input and output to create figures
* _Cell_type_manipulation_  
Scripts to create the manipulated datasets for the analysis of the influence of cell type resolution for Q2    
Scripts, input and output to create figures
* _Donor_subsets_    
Scripts to run partitioned variance in the BrainSCOPE dataset  
Scripts to create the manipulated datasets for the analysis of the influence of donors for Q2  
Scripts, input and output to create figures

_Supplement_  
Scripts used for scraping to HCA website, used to determine median number of individuals in scRNA datasets  
Output of runtimes for the methods used in Q1 - Outcome 1







