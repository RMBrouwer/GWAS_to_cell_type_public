#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Expects data was in .h5ad format 
QC steps from that script: remove cells that have #genes detected < 200 (none) and those with mitochondria-specific genes > 5% 
Genes were filtered on having a disambiguous mouse-human homolog (if applicable) and with ensemble ID 
This script creates input files for EPIC

This script uses the file EPIC_gene_loc

EPIC 

1. Include the top 8000 most variables genes (originally using a function from Seurat; using the scanpy highly variable genes function)
2. Count matrix to log((1000000 × UMIs/total UMIs)/gene_length) + 1) for the top 8000 genes
2a. THIS VERSION OF THE SCRIPT FOLLOWS EPICS LOGTRANSFORM (FIRST MEAN, THEN TRANSFORM INSTEAD OF THE OTHER WAY AROUND)
@author: rachel
"""


import os
import anndata
import scanpy as sc
import pandas as pd
import numpy as np
import scipy
import sys
import math

dataset_id = str(sys.argv[1])
processed_dir=str(sys.argv[2])
epicdir=str(sys.argv[3]) 



locfile="/projects/0/vusr0455/reference_data/epic/extdata/gene.noMHC.loc"

# read data 
adata = anndata.read_h5ad(processed_dir + '/'+ dataset_id + '.h5ad')

# we need data transformation (log2(TPM/gene_length + 1)) but that is too big to be stored in a new datafile

# compute differentially expressed genes per cell and cell type in chunks of 1000 genes

# EPIC uses RPKM which means that we need to adjust for gene length

gene_loc = pd.read_table(locfile,header=None)
gene_loc.columns =  ['ensembl', 'chromosome_name', 'start_position', 'end_position', "strand"]

gene_loc['mult_factor_gene_length'] = 1000/(gene_loc['end_position'] - gene_loc['start_position'])

test = adata.var.copy()
test.index.name=None
merged = pd.merge(test,gene_loc, how='left',left_on='ensembl',right_on='ensembl')
merged.index=merged['ensembl']
adata.var = merged
adata.var.index.name=None


# Filter all the genes that are not in the EPIC gene location file (likely MHC genes)
adata = adata[:,~adata.var['mult_factor_gene_length'].isnull()]

# Filter all the genes that do not have an enseml ID (these are used downstream in the EPIC pipeline)
adata = adata[:,~adata.var['ensembl'].isnull()]

# Now select only the most variable genes (the Seurat function used in EPIC that determines the variable genes is on the raw counts; this fits into memory (in contrast to the log transformed data)
# The Seurat function that was used is implemented in scanpy (not tested whether this results in the same output though). 

sc.pp.highly_variable_genes(adata, flavor="seurat_v3",n_top_genes=8000)

# First normalize to counts per million
sc.pp.normalize_total(adata,target_sum=1e6)

# secondly we need column wise multiplication per gene
adata.X = adata.X.dot(scipy.sparse.diags(np.array(adata.var['mult_factor_gene_length'])))

adata = adata[:,adata.var['highly_variable'] == True]
gene_ids=adata.var['ensembl']

def log2p1(x):
    return(math.log(1+x,2))

# determine which levels are present in the data:

levels = [col[10:] for col in adata.obs.columns if 'cell_type_level' in col]
print("cell type levels found:")
print(levels)

for lvl in levels: 
    
    # matrix to store the differential expression P-values and the scaled values
    adata2 = adata[adata.obs['keep_' + lvl]==True]

    cts = adata2.obs['cell_type_' + lvl].unique()
    cts = [element for element in cts if str(element) != "nan"]
    num_ct = len(cts)
    mean_log_data = pd.DataFrame(data=None, columns=cts + ['Average'], index=gene_ids, dtype=float)


    for ct in cts:
        mean_log_data.loc[:,ct] = adata2[adata2.obs['cell_type_' + lvl]==ct,:].X.mean(0).transpose()  
        mean_log_data.loc[:,ct] = mean_log_data.loc[:,ct].apply(log2p1)

    # Add an "Average" over all the cell types
    mean_log_data['Average'] = mean_log_data.iloc[:,range(0,num_ct)].mean(1)

    # write to file to be used in EPIC
    mean_log_data.columns = [w.replace(' ', '_') for w in mean_log_data.columns]
    mean_log_data.to_csv(epicdir+'/'+ dataset_id + "." + lvl + "_rpkm.csv",sep=",",header = True,index_label="Gene")

    gene_loc_tmp = gene_loc.iloc[[x for x in gene_loc.index if gene_loc.loc[x,'ensembl'] in gene_ids]]
    gene_loc_tmp.to_csv(epicdir+'/' + dataset_id + "." + lvl + "_loc.csv",sep=",", header=True,index=False)



