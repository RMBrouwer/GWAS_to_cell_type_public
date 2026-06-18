#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May 13 15:17:20 2025
Preprocessing of CMC data: select 10 subgroups of random subjects; then create a h5ad file from these for further processing
Data is part of the brainSCOPE paper (Emani et al., 2024)
@author: rachel
"""

import os
os.chdir("/Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/")

#start up scanpy and pandas
import pandas as pd
import scipy
import scanpy as sc
import numpy as np
import anndata
import helper_functions

fn = "PEC2_sample_metadata.txt"
meta = pd.read_table(fn,sep="\t")

# select the healthy controls from CMC
meta = meta[meta['Cohort'] == "CMC"]
meta =  meta[meta['Disorder'] == "control"]

np.random.seed(2204)
meta_indices = list(meta.index)
subsetno = 1

while len(meta_indices) >= 5:
    adatas=[]
    select = np.random.choice(meta_indices, size=(5), replace=False)
    subset_IDs = list(meta.loc[select,'Individual_ID'])   
    meta_indices = [x for x in meta_indices if x not in select]
    
    # for this subset of data, create a h5ad dataset
    for s in subset_IDs:
        print(s)
        expr = pd.read_table("downloaded_input_data/snrna_expr_matrices/CMC/" + s + "-annotated_matrix.txt.gz",compression="gzip")
        if (sum(expr.iloc[:,1:].sum(axis=1) % 1) ) != 0: 
            print("WARNING: data contains floats")
        obs_pd = pd.DataFrame([x.split(".")[0] for x in expr.columns[1:]])
        obs_pd['id'] = s
        obs_pd.columns = ['cell_type_level_1','id']
        obs_pd.index = expr.columns[1:]
        genes = pd.DataFrame(expr['featurekey'],index=expr['featurekey'])
        genes['symbol'] = genes.index
        expr_new = expr.iloc[:,1:].astype("int")
        adata_new = anndata.AnnData(X=expr_new.transpose(), obs = obs_pd, var=genes)
        adata_new.obs.index = s + '_' + adata_new.obs.index
        adatas = adatas + [adata_new]
        
    adata = anndata.concat(adatas)
    
    
    
    # QC on this subset of data
    MT_genes = [gene for gene in adata.var.index if gene.startswith('MT-')]
    # No MT genes in the dataset (assuming these have been QCed
    # now filtering: accept cells with at least 200 detected genes 
    sc.pp.filter_cells(adata, min_genes=200)

    # add ENSG gene names and filter out the genes that have no ENSG ID
    adata.var['symbol'] = adata.var.index
    helper_functions.add_gene_names_human(adata,'symbol','Ensembl gene ID')
    adata = adata[:,~adata.var['ensembl'].isna()]
    adata = adata[:,~adata.var['ensembl'].duplicated(keep=False)]
    adata.obs['keep_level_1'] = True
    adata.obs['total_counts'] = adata.X.sum(axis=1) 
    
    adata.X = scipy.sparse.csr_matrix(adata.X)
    adata.write_h5ad("CMC_subsets/CMC_subset_" + str(subsetno) + ".h5ad")
    subsetno = subsetno + 1
    
    
 

for i in range(1,11):
    adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
    print(i,adata.shape)


# repeat in 5 subsets of 10, and 2 subsets of 25


np.random.seed(1607)
meta_indices = list(meta.index)
subsetno = 21

while len(meta_indices) >= 10:
    adatas=[]
    select = np.random.choice(meta_indices, size=(10), replace=False)
    subset_IDs = list(meta.loc[select,'Individual_ID'])   
    meta_indices = [x for x in meta_indices if x not in select]
    
    # for this subset of data, create a h5ad dataset
    for s in subset_IDs:
        print(s)
        expr = pd.read_table("downloaded_input_data/snrna_expr_matrices/CMC/" + s + "-annotated_matrix.txt.gz",compression="gzip")
        if (sum(expr.iloc[:,1:].sum(axis=1) % 1) ) != 0: 
            print("WARNING: data contains floats")
        obs_pd = pd.DataFrame([x.split(".")[0] for x in expr.columns[1:]])
        obs_pd['id'] = s
        obs_pd.columns = ['cell_type_level_1','id']
        obs_pd.index = expr.columns[1:]
        genes = pd.DataFrame(expr['featurekey'],index=expr['featurekey'])
        genes['symbol'] = genes.index
        expr_new = expr.iloc[:,1:].astype("int")
        adata_new = anndata.AnnData(X=expr_new.transpose(), obs = obs_pd, var=genes)
        adata_new.obs.index = s + '_' + adata_new.obs.index
        adatas = adatas + [adata_new]
        
    adata = anndata.concat(adatas)
    
    
    
    # QC on this subset of data
    MT_genes = [gene for gene in adata.var.index if gene.startswith('MT-')]
    # No MT genes in the dataset (assuming these have been QCed
    # now filtering: accept cells with at least 200 detected genes 
    sc.pp.filter_cells(adata, min_genes=200)

    # add ENSG gene names and filter out the genes that have no ENSG ID
    adata.var['symbol'] = adata.var.index
    helper_functions.add_gene_names_human(adata,'symbol','Ensembl gene ID')
    adata = adata[:,~adata.var['ensembl'].isna()]
    adata = adata[:,~adata.var['ensembl'].duplicated(keep=False)]
    adata.obs['keep_level_1'] = True
    adata.obs['total_counts'] = adata.X.sum(axis=1) 
    
    adata.X = scipy.sparse.csr_matrix(adata.X)
    adata.write_h5ad("CMC_subsets/CMC_subset_" + str(subsetno) + ".h5ad")
    subsetno = subsetno + 1
    
for i in range(21,26):
    adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
    print(i,adata.shape)


np.random.seed(804)
meta_indices = list(meta.index)
subsetno = 31

while len(meta_indices) >= 25:
    adatas=[]
    select = np.random.choice(meta_indices, size=(25), replace=False)
    subset_IDs = list(meta.loc[select,'Individual_ID'])   
    meta_indices = [x for x in meta_indices if x not in select]
    
    # for this subset of data, create a h5ad dataset
    for s in subset_IDs:
        print(s)
        expr = pd.read_table("downloaded_input_data/snrna_expr_matrices/CMC/" + s + "-annotated_matrix.txt.gz",compression="gzip")
        if (sum(expr.iloc[:,1:].sum(axis=1) % 1) ) != 0: 
            print("WARNING: data contains floats")
        obs_pd = pd.DataFrame([x.split(".")[0] for x in expr.columns[1:]])
        obs_pd['id'] = s
        obs_pd.columns = ['cell_type_level_1','id']
        obs_pd.index = expr.columns[1:]
        genes = pd.DataFrame(expr['featurekey'],index=expr['featurekey'])
        genes['symbol'] = genes.index
        expr_new = expr.iloc[:,1:].astype("int")
        adata_new = anndata.AnnData(X=expr_new.transpose(), obs = obs_pd, var=genes)
        adata_new.obs.index = s + '_' + adata_new.obs.index
        adatas = adatas + [adata_new]
        
    adata = anndata.concat(adatas)
    
    
    
    # QC on this subset of data
    MT_genes = [gene for gene in adata.var.index if gene.startswith('MT-')]
    # No MT genes in the dataset (assuming these have been QCed
    # now filtering: accept cells with at least 200 detected genes 
    sc.pp.filter_cells(adata, min_genes=200)

    # add ENSG gene names and filter out the genes that have no ENSG ID
    adata.var['symbol'] = adata.var.index
    helper_functions.add_gene_names_human(adata,'symbol','Ensembl gene ID')
    adata = adata[:,~adata.var['ensembl'].isna()]
    adata = adata[:,~adata.var['ensembl'].duplicated(keep=False)]
    adata.obs['keep_level_1'] = True
    adata.obs['total_counts'] = adata.X.sum(axis=1) 
    
    adata.X = scipy.sparse.csr_matrix(adata.X)
    adata.write_h5ad("CMC_subsets/CMC_subset_" + str(subsetno) + ".h5ad")
    subsetno = subsetno + 1
    
for i in range(31,33):
    adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
    print(i,adata.shape)


