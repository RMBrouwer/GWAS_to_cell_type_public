#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May 13 15:17:20 2025
Subselection of CMC data: downsample to a certain number of cells per cluster, randomly (hence representative of the original potentially inbalanced design, and with an equal number of cells per subject)
Data is part of the brainSCOPE paper (Emani et al., 2024)
@author: rachel
"""

import os
import anndata
import pandas as pd
import numpy as np


np.random.seed(101)
os.chdir("/Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/")

adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(1) + ".h5ad", backed="r")
Numcts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
Numcts.columns = ['subset_1_total']
 
for j in [20,50,100,200,500,1000]:
    cell_types = adata.obs['cell_type_level_1'].values
    inx=adata.obs.groupby('cell_type_level_1',observed=False).apply(lambda x: x.sample(min(j,len(x))),include_groups=False).index
    inx2 = [x[1] for x in inx]
    outCr=adata[inx2].to_memory()
    subset_counts = pd.DataFrame(outCr.obs['cell_type_level_1'].value_counts())
    subset_counts.columns = ['subset_' + str(1) + '_Cr' + str(j)]
    Numcts  = pd.merge(Numcts, subset_counts, on='cell_type_level_1',how='outer')
    outCr.write_h5ad("CMC_subsets/CMC_subset_" + str(1)+ '_Cr' + str(j) + ".h5ad")    


for i in range(2,11):
    adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
    adata_counts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
    adata_counts.columns = ['subset_' + str(i) + '_total' ]
    Numcts  = pd.merge(Numcts, adata_counts, on='cell_type_level_1',how='outer')

    for j in [20,50,100,200,500,1000]:
        cell_types = adata.obs['cell_type_level_1'].values
        inx=adata.obs.groupby('cell_type_level_1',observed=False).apply(lambda x: x.sample(min(j,len(x))),include_groups=False).index
        inx2 = [x[1] for x in inx]
        outCr=adata[inx2].to_memory()
        subset_counts = pd.DataFrame(outCr.obs['cell_type_level_1'].value_counts())
        subset_counts.columns = ['subset_' + str(i) + '_Cr' + str(j)]
        Numcts  = pd.merge(Numcts, subset_counts, on='cell_type_level_1',how='outer')
        outCr.write_h5ad("CMC_subsets/CMC_subset_" + str(i) + '_Cr' + str(j) + ".h5ad")

Numcts = Numcts.fillna(0).astype('int64')
Numcts.to_csv('Subsets_cell_type_composition_N5_Cr.txt')


# Now repeat but instead of randomly selecting from the cluster, we randomly select from the cells per individual, in such way that we keep the total amount of cells equal to the requested number

np.random.seed(678)
adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(1) + ".h5ad", backed="r")
Numcts_Cb = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
Numcts_Cb.columns = ['subset_1_total']
 
for j in [20,50,100,200,500,1000]:
    cell_types = adata.obs['cell_type_level_1'].values
    subset_counts = pd.DataFrame(index=cell_types.unique(),columns=['subset_' + str(1) + '_Cb' + str(j)])
    inx=adata.obs.groupby(['cell_type_level_1','id'],observed=False).apply(lambda x: x.sample(min(int(j/10),len(x))),include_groups=False).index
    inx2 = [x[2] for x in inx]
    outCr=adata[inx2].to_memory()
    outtab = pd.crosstab(outCr.obs['cell_type_level_1'],outCr.obs['id'])
    for row in outtab.index:
        subset_counts.loc[row,'subset_' + str(1) + '_Cb' + str(j)] = ("/").join([str(x) for x in list(outtab.loc[row])])
    subset_counts.index.name='cell_type_level_1'
    Numcts_Cb  = pd.merge(Numcts_Cb, subset_counts, on='cell_type_level_1',how='outer')
    outCr.write_h5ad("CMC_subsets/CMC_subset_" + str(1)+ '_Cb' + str(j) + ".h5ad")    
    
    
for i in range(2,11):
     adata = anndata.read_h5ad("CMC_subsets/CMC_subset_" + str(i) + ".h5ad", backed="r")
     adata_counts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
     adata_counts.columns = ['subset_' + str(i) + '_total']
     adata_counts.fillna(0).astype('int64')
     Numcts_Cb = pd.merge(Numcts_Cb, adata_counts, on='cell_type_level_1',how='outer')
     for j in [20,50,100,200,500,1000]:
         cell_types = adata.obs['cell_type_level_1'].values
         subset_counts = pd.DataFrame(index=cell_types.unique(),columns=['subset_' + str(i) + '_Cb' + str(j)])
         inx=adata.obs.groupby(['cell_type_level_1','id'],observed=False).apply(lambda x: x.sample(min(int(j/10),len(x))),include_groups=False).index
         inx2 = [x[2] for x in inx]
         outCr=adata[inx2].to_memory()
         outtab = pd.crosstab(outCr.obs['cell_type_level_1'],outCr.obs['id'])
         for row in outtab.index:
             subset_counts.loc[row,'subset_' + str(i) + '_Cb' + str(j)] = ("/").join([str(x) for x in list(outtab.loc[row])])
         subset_counts.index.name='cell_type_level_1'
         Numcts_Cb  = pd.merge(Numcts_Cb, subset_counts, on='cell_type_level_1',how='outer')
         outCr.write_h5ad("CMC_subsets/CMC_subset_" + str(i)+ '_Cb' + str(j) + ".h5ad")    

    
Numcts_Cb = Numcts_Cb.fillna('0/0/0/0/0').astype('str')
Numcts_Cb.to_csv('Subsets_cell_type_composition_N5_Cb.txt')

    

np.random.seed(131)
os.chdir("/Users/rachel/Documents/projects/scRNA_to_cell_type_benchmark/influences_of_individual/")

adata = anndata.read_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(21) + ".h5ad", backed="r")
Numcts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
Numcts.columns = ['subset_21_total']
 
for j in [20,50,100,200,500,1000]:
    cell_types = adata.obs['cell_type_level_1'].values
    inx=adata.obs.groupby('cell_type_level_1',observed=False).apply(lambda x: x.sample(min(j,len(x))),include_groups=False).index
    inx2 = [x[1] for x in inx]
    outCr=adata[inx2].to_memory()
    subset_counts = pd.DataFrame(outCr.obs['cell_type_level_1'].value_counts())
    subset_counts.columns = ['subset_' + str(21) + '_Cr' + str(j)]
    Numcts  = pd.merge(Numcts, subset_counts, on='cell_type_level_1',how='outer')
    outCr.write_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(21)+ '_Cr' + str(j) + ".h5ad")    


for i in range(22,26):
    adata = anndata.read_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(i) + ".h5ad", backed="r")
    adata_counts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
    adata_counts.columns = ['subset_' + str(i) + '_total' ]
    Numcts  = pd.merge(Numcts, adata_counts, on='cell_type_level_1',how='outer')

    for j in [20,50,100,200,500,1000]:
        cell_types = adata.obs['cell_type_level_1'].values
        inx=adata.obs.groupby('cell_type_level_1',observed=False).apply(lambda x: x.sample(min(j,len(x))),include_groups=False).index
        inx2 = [x[1] for x in inx]
        outCr=adata[inx2].to_memory()
        subset_counts = pd.DataFrame(outCr.obs['cell_type_level_1'].value_counts())
        subset_counts.columns = ['subset_' + str(i) + '_Cr' + str(j)]
        Numcts  = pd.merge(Numcts, subset_counts, on='cell_type_level_1',how='outer')
        outCr.write_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(i) + '_Cr' + str(j) + ".h5ad")

Numcts = Numcts.fillna(0).astype('int64')
Numcts.to_csv('Subsets_cell_type_composition_N10_Cr.txt')

    
np.random.seed(6712)
adata = anndata.read_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(21) + ".h5ad", backed="r")
Numcts_Cb = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
Numcts_Cb.columns = ['subset_21_total']
 
for j in [20,50,100,200,500,1000]:
    cell_types = adata.obs['cell_type_level_1'].values
    subset_counts = pd.DataFrame(index=cell_types.unique(),columns=['subset_' + str(21) + '_Cb' + str(j)])
    inx=adata.obs.groupby(['cell_type_level_1','id'],observed=False).apply(lambda x: x.sample(min(int(j/5),len(x))),include_groups=False).index
    inx2 = [x[2] for x in inx]
    outCr=adata[inx2].to_memory()
    outtab = pd.crosstab(outCr.obs['cell_type_level_1'],outCr.obs['id'])
    for row in outtab.index:
        subset_counts.loc[row,'subset_' + str(21) + '_Cb' + str(j)] = ("/").join([str(x) for x in list(outtab.loc[row])])
    subset_counts.index.name='cell_type_level_1'
    Numcts_Cb  = pd.merge(Numcts_Cb, subset_counts, on='cell_type_level_1',how='outer')
    outCr.write_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(21)+ '_Cb' + str(j) + ".h5ad")    
    
    
for i in range(22,26):
     adata = anndata.read_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(i) + ".h5ad", backed="r")
     adata_counts = pd.DataFrame(adata.obs['cell_type_level_1'].value_counts())
     adata_counts.columns = ['subset_' + str(i) + '_total']
     adata_counts.fillna(0).astype('int64')
     Numcts_Cb = pd.merge(Numcts_Cb, adata_counts, on='cell_type_level_1',how='outer')
     for j in [20,50,100,200,500,1000]:
         cell_types = adata.obs['cell_type_level_1'].values
         subset_counts = pd.DataFrame(index=cell_types.unique(),columns=['subset_' + str(i) + '_Cb' + str(j)])
         inx=adata.obs.groupby(['cell_type_level_1','id'],observed=False).apply(lambda x: x.sample(min(int(j/5),len(x))),include_groups=False).index
         inx2 = [x[2] for x in inx]
         outCr=adata[inx2].to_memory()
         outtab = pd.crosstab(outCr.obs['cell_type_level_1'],outCr.obs['id'])
         for row in outtab.index:
             subset_counts.loc[row,'subset_' + str(i) + '_Cb' + str(j)] = ("/").join([str(x) for x in list(outtab.loc[row])])
         subset_counts.index.name='cell_type_level_1'
         Numcts_Cb  = pd.merge(Numcts_Cb, subset_counts, on='cell_type_level_1',how='outer')
         outCr.write_h5ad("CMC_subsets/Subsets_input/CMC_subset_" + str(i)+ '_Cb' + str(j) + ".h5ad")    

    
Numcts_Cb = Numcts_Cb.fillna('0/0/0/0/0/0/0/0/0/0').astype('str')
Numcts_Cb.to_csv('Subsets_cell_type_composition_N10_Cb.txt')

