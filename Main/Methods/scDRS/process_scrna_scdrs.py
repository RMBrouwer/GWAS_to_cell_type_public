# This script prepares the h5ad input for scdrs
# Author: Tanya Phung (t.n.phung@vu.nl)
# Date: 2023-06-29
# Edited to match the generic format of our scRNA datasets by Rachel Brouwer on 08/11/23


import scanpy as sc
import anndata
import pandas as pd
import argparse
import os
import sys


def main(args):
    # read in the scRNAseq data
    adata_original = anndata.read_h5ad(args.h5ad, backed="r")
    level = args.level
    keep_column = "keep_" + level

    # adata_original.var.reset_index(inplace=True)

    # because the scRNAseq data contains cells that do not have an annotation and genes that don't have ensemble, it might be cleaner to create a filtered adata where:
    # cells that don't have a cell type annotation (NaN) will be removed and cells where the number of cells for that cell type is < 2
    # genes that were not convertible to ensembl
    adata_temp = anndata.AnnData(X = adata_original[adata_original.obs[keep_column]== True].X, obs=adata_original.obs[adata_original.obs[keep_column] == True], var=adata_original.var) #subset based on the cells

    gene_list = adata_original.var[adata_original.var["ensembl"].notnull()].index.values.tolist() #this obtains a list of gene in symbol that has an ensemble conversion
    adata = adata_temp[:, gene_list].copy() #subset based on the genes (keep the genes if it was converted to ensemble successfully)

    # now, adata.X is the matrix in numpy format where row is cell ID and column is the gene
    adata_nrow = adata.shape[0]
    adata_ncol = adata.shape[1]
    print(f"adata has {adata_nrow} rows (cells) and {adata_ncol} columns (genes)")

    # set the cell id to be the index of the pandas adata.obs (already the case for the Brainscapes_VTA_human data) 
#    adata.obs.set_index('sample_name', inplace=True) #NOTE THAT the key sample_name might differ with other datasets. 
    adata.obs.index.name = None
    
    adata.var['original_index'] = adata.var.index
    adata.var.set_index('ensembl', inplace=True) 
    adata.var.index.name = "ensembl"
    adata.X=adata.X.astype("float64")
    adata.write(args.out_h5ad)

    # generating the `.cov` file. The `.cov` file is necessary for input to scDRS
    df_cov = pd.DataFrame(index=adata.obs.index)
    df_cov['const'] = 1
    df_cov['n_genes'] = (adata.X>0).sum(axis=1)
    df_cov.to_csv(args.out_cov, sep='\t')
def parse_args():
    parser = argparse.ArgumentParser(description='Process h5ad to use as inputs for scdrs')
    parser.add_argument('--h5ad', required=True, help='Path to the h5ad data. This is the file after the "preprocessing" step.')
    parser.add_argument('--level', required=False, help='Indicate the level of cell type annotation. For ABA, we have 3 accepted level: level_1, level_2, and level_3.')
    parser.add_argument('--out_h5ad', required=True, help='Name of the output file for h5ad.')
    parser.add_argument('--out_cov', required=True, help='Name of the output file for cov.')
    return parser.parse_args()


main(parse_args())

