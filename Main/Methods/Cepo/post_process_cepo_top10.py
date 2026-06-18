
# script to create top 10% cepo values (of genes with sufficient expression) output is a continuous measure per cell type per gene

import pandas as pd
import argparse
import os



def get_top_perc(ctmatrix,perc, ldsc_outdir):
        """ ctmatrix is a pandas dataframe containing a parameter of interest; rows (celltypes) and columns (genes)
            the top "perc" percentage of genes for each celltype will be written to the outputfile 
        """ 
        # Initialize outfile for magma
        for ct in ctmatrix.index:
            sorted = ctmatrix.loc[ct].sort_values(ascending=False)
            # remove the nonzero values
            sorted=sorted[sorted>0]
            numexpressed = len(sorted)
            maxincl=sorted[round(perc*numexpressed)-1]
            ct_fmt0 = ct.replace(' ',"_")
            ct_fmt = ct_fmt0.replace('/',"_")
            print(ct)
            print(ct_fmt)
            # write outfile for ldsc
            ct_outfile = open(os.path.join(ldsc_outdir, ct_fmt + ".txt"), "w")
            ctmatrix.loc[ct][ctmatrix.loc[ct]>=maxincl].to_csv(ct_outfile,sep="\t",header=False) 
            ct_outfile.close()
        
def main(args):

    cepo_orig = pd.read_table(args.cepo_input, sep="\t")
    cepo_orig.set_index(cepo_orig.columns[0], inplace=True)
    print(cepo_orig.head)
    cepo=cepo_orig.transpose()
     
    get_top_perc(cepo, 0.1, args.outdir_ldsc)
    

def parse_args():
    parser = argparse.ArgumentParser(description='Generate top-10% from continuous data.')
    parser.add_argument('--cepo_input', required=True, help='Path to the input file.')
    parser.add_argument('--outdir_ldsc', required=True, help='Path to the output directory where ldsc genelists are stored')
    return parser.parse_args()


main(parse_args())


