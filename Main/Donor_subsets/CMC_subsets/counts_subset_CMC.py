#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May 13 15:17:20 2025
Preprocessing of CMC data: count the number of cells per cell type, per subset
Data is part of the brainSCOPE paper (Emani et al., 2024)
@author: rachel
"""

import os
import anndata
import pandas as pd
import random
os.chdir("/Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/")

adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(1) + ".h5ad", backed="r")

Numcts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
Numcts.columns = ['subset_31']

for i in range(2,11):
    adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
    print(i,adata.shape)
    subset = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
    subset.columns = ['subset_' + str(i)]
    Numcts  = pd.merge(Numcts, subset, on='cell_type_level_1',how='outer')

Numcts = Numcts.fillna(0).astype('int64')
Numcts.to_csv("Subsets_cell_type_composition_setsize_5.txt")


adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(21) + ".h5ad", backed="r")
Numcts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
Numcts.columns = ['subset_21']

for i in range(22,26):
    adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
    print(i,adata.shape)
    subset = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
    subset.columns = ['subset_' + str(i)]
    Numcts  = pd.merge(Numcts, subset, on='cell_type_level_1',how='outer')

Numcts = Numcts.fillna(0).astype('int64')

Numcts.to_csv("Subsets_cell_type_composition_setsize_10.txt")

adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(31) + ".h5ad", backed="r")
Numcts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
Numcts.columns = ['subset_31']

for i in range(32,33):
    adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
    print(i,adata.shape)
    subset = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
    subset.columns = ['subset_' + str(i)]
    Numcts  = pd.merge(Numcts, subset, on='cell_type_level_1',how='outer')

Numcts = Numcts.fillna(0).astype('int64')

Numcts.to_csv("Subsets_cell_type_composition_setsize_25.txt")
