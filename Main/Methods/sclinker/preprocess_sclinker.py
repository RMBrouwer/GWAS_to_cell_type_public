#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Mar 10 10:58:40 2023
Expects data was in .h5ad format 
QC steps from that script: remove cells that have #genes detected < 200 (none) and those with mitochondria-specific genes > 5% 
Genes were filtered on having a disambiguous mouse-human homolog (if applicable) and with ensemble ID 
This script creates input files for sclinker

SCLINKER scRNA preprocessing

1. Count matrix to log(10,000 × UMIs/total UMIs + 1)
2. Nonparametric Wilcoxon’s rank-sum test for differential expression (DE) between each cell type versus other cell types and compute a P value for each gene, using scanpy's sc.tl.rank_genes_groups function. 
   P values to X = −2log(P), which follows a chi2(2df) distribution; these transformed values are converted to a grade between 0 and 1 using the minimum/maximum (min/max) normalization g = (X – min(X))/(max(X) – min(X)), resulting in a relative weighting of genes in each program (i.e. cell type).

NOTE: even though we added ENSG gene names and filtered the mouse genes based on having a human homolog, this script will output the gene "symbol" names as these are required for sclinker
@author: Rachel Brouwer
"""


import os
import anndata
import scanpy as sc
import numpy as np
import scipy
import sclinker_helper_functions
import sys
import json
import pandas as pd



dataset_id = sys.argv[1]
jsonfilename = sys.argv[2]

with open(jsonfilename, "r") as jsonfile:
    config = json.load(jsonfile) # Reading the file
    jsonfile.close()

processed_dir=os.path.join(config["scRNA_input_dir"],dataset_id)
sclinker_outdir=os.path.join(config["sclinker_data"],"preprocess_scRNA/") + dataset_id

# read data (leaving the matrix on disk)
adata = anndata.read(processed_dir + '/'+ dataset_id + '.h5ad',backed='r')

adata.obs['mult_factor'] = 10000/adata.obs['total_counts']

# we need data transformation (log2(TPM + 1)) but that is too big to be stored in a new datafile
# for sclinker we need differential expression per gene, we can compute that per gene if we have the total number of transcripts per cell 
# this variable was added in the previous QC step

# compute differentially expressed genes per cell and cell type in chunks of 5000 genes
steps = 5000
start = 0
chunk = 0

adata = adata[:,~pd.isnull(adata.var['ensembl'])].to_memory()

Ngenes = adata.var.shape[0]
levels = [col[10:] for col in adata.obs.columns if 'cell_type_level' in col]
print("cell type levels found:")
print(levels)
levels = config["levels"]

while start < Ngenes:
    end = min(start + steps, Ngenes)
    adata_subset = adata.X[:,range(start,end)]
    # this complicated expresion is needed because we do manual normalization in a subset of the data (we need to row-wise multiply by 10000/N_transcripts - stored in mult_factor, we do that by taking the dot product of a diagonal matrix with multiplication factors on the diagonal and the original data)
    adata_subset2 = sc.pp.log1p(scipy.sparse.diags(np.array(adata.obs.loc[:,'mult_factor'])).dot(adata_subset),base=2)
    adata_subset3 = anndata.AnnData(X=adata_subset2,obs=adata.obs,var=adata.var.iloc[range(start,end),:])
        
    for lvl in levels:
        cell_type_key = 'cell_type_' + lvl 
        filter_key = 'keep_' + lvl
        adata_subset4 = adata_subset3[adata_subset3.obs[filter_key]]
        sc.tl.rank_genes_groups(adata_subset4, cell_type_key, key_added=cell_type_key + '_DE', use_raw=False, method='wilcoxon',n_genes=adata_subset4.shape[1])
        sclinker_helper_functions.write_celltypeprogram_matrix_in_parts(adata_subset4,sclinker_outdir,dataset_id,cell_type_key,lvl,chunk)
    
    print(str(end) + " genes now processed")
    chunk += 1
    start = start + steps

    # Now concatenate all the outputfiles that sclinker produces (subsets of genes)
for filetype in ['_logfold','_score', '_pval']:
    for lvl in levels:
        os.system("cat " + sclinker_outdir + "/" + dataset_id + filetype + "_" + lvl + "_chunk_0* > " + sclinker_outdir + "/" + dataset_id + "." + lvl + filetype + ".csv")
        for i in range(1,chunk):
           os.system("tail -n +2 " + sclinker_outdir + "/" + dataset_id + filetype + "_" + lvl + "_chunk_" + str(i) + ".csv >> " + sclinker_outdir + "/" + dataset_id + "." + lvl + filetype + ".csv")

os.system("rm " + sclinker_outdir + "/" + dataset_id + "*_chunk*")

# compute the genescores based on the full dataset: 

for lvl in levels:
    scoremtxs = pd.read_csv("%s/%s.%s_score.csv"%(sclinker_outdir,dataset_id,lvl),index_col=0)
    scoremtxs.index = [x.upper() for x in scoremtxs.index]
    scoremtxs = scoremtxs.clip(lower=0)
    scoremtxs = pd.DataFrame(scipy.stats.norm.sf(scoremtxs), index=scoremtxs.index, columns=scoremtxs.columns)
    scoremtxs=scoremtxs+1e-08
    scoremtxs = -2*np.log(scoremtxs)
    # min max normalization
    scoremtxs = (scoremtxs - scoremtxs.min())/(scoremtxs.max()-scoremtxs.min())
    scoremtxs.to_csv("%s/%s.%s_genescores.csv"%(sclinker_outdir, dataset_id,lvl))

