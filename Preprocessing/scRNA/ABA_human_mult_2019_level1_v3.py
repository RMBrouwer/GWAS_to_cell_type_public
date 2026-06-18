#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Jan 26 12:19:03 2022
Preprocessing for Allen Brain Human Cortex dataset level 1 
Downloaded on 28/06/2021 from https://portal.brain-map.org/atlases-and-data/rnaseq - smart-seq 2019.  
Edit 25/10/22: adding a sparse row-stored matrix for further processing in R
@author: Rachel Brouwer
"""

import os
import anndata
import scipy.sparse
import pandas as pd
import scanpy as sc
import single_cell_helper_functions_v2

dataset_id = 'ABA_human_mult_2019_level1'

basedir='/Users/rachel/Documents/single_cell/python_processing/'
rawdir=os.path.join(basedir,'raw/input',dataset_id)
processed_dir=os.path.join(basedir,'processed',dataset_id)

# expression matrix
fn = rawdir + '/matrix.csv.gz'
adata = anndata.read_text(fn,delimiter=",")
adata.X = scipy.sparse.csc_matrix(adata.X)	

fn2 = rawdir + '/metadata.csv'
metadata_obs = pd.read_csv(fn2,index_col='sample_name')
adata.obs = adata.obs.join(metadata_obs, how="left", on=adata.obs.index)

# remove the column outlier_type as it only contains NAs after filtering on the outliers
adata.obs = adata.obs.loc[:,adata.obs.columns != 'outlier_type']
adata.obs.rename(columns={'subclass_label':'cell_type'},inplace=True)

#remove those cells that are marked as outliers by the authors
adata = adata[~adata.obs.outlier_call,:]


fn3 = rawdir + "/human_MTG_2018-06-14_genes-rows.csv"
metadata_var = pd.read_csv(fn3, index_col="gene")
adata.var = adata.var.join(metadata_var,how="left",on=adata.var.index)
adata.var['symbol'] = adata.var.index

entrez_mt_genes = [4508,4509,4512,4513,4514,4519,4535,4536,4537,4538,4539,4540,4541,4549,4550,4553,4511,4555,4556,4558,4563,4564,4565,4566,4567,4568,4569,4570,4571,4572,4573,4574,4575,4576,4577,4578,4579]
mito_genes = [x for x in metadata_var['entrez_id'] if x in entrez_mt_genes ] 

adata.var.rename(columns={ "entrez_id" : "NCBI Gene ID"},inplace=True)
single_cell_helper_functions_v2.add_gene_names_human(adata, "NCBI Gene ID", "Ensembl gene ID")

# instead of this:
# sc.pp.filter_cells(adata,min_genes=200)
# run this: (less memory)

adata.obs['N_transcripts'] = adata.X.sum(axis=1)
adata.obs['N_mito'] = adata.X[:,[x in mito_genes for x in adata.var['NCBI Gene ID']]].sum(axis=1)
adata.obs['mult_factor'] = 10000/adata.obs['N_transcripts']
adata.obs['mito_filter'] = adata.obs['N_mito']/adata.obs['N_transcripts'] > 0.10
adata.obs['N_genes'] = (adata.X > 0).sum(axis=1)

# now filter on:
# 1: cells with too much mitochondrial DNA or too little genes detected
# 2: genes that have an ensemble ID and are not mitochondrial
adata = adata[adata.obs['N_genes'] > 200,:]
adata = adata[adata.obs['mito_filter'] == False,:]
adata = adata[:,~adata.var['ensembl'].isnull()]
adata = adata[:,[not x in mito_genes for x in adata.var['NCBI Gene ID']]]


if not os.path.exists(processed_dir):
    os.mkdir(processed_dir)
adata.write_h5ad(processed_dir + '/'+ dataset_id + '.h5ad')

