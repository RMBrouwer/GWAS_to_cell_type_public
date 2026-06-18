import os

rule all:
    input:
        expand(os.path.join(config["fuma_out"], "{lvl}/{GWAS}/{id}_magma.gsa.out.rmComment"), GWAS=config["traits"], id=config["scrnas"], lvl=config['levels'])


rule compute_sumstat:
    input:
        os.path.join(config["scrna_dir"],"{id}/", "{id}.h5ad")
    output:
        os.path.join(config["base_dir"], "Processed_scRNA/data/magma/{id}/{lvl}/", "means_cell_log_counts_pM.tsv")
    params:
        outdir = os.path.join(config["base_dir"], "Processed_scRNA/data/magma/{id}/{lvl}")
    resources:
        mem_mb=28000
    benchmark:
        os.path.join(config["fuma_out"],"benchmarks/compute_sumstats_fuma_{id}_{lvl}.tsv")
    shell:
        """
 	if [ ! -d {params.outdir} ]
	then
	mkdir -p {params.outdir}
	fi
        python /home/brouwer2/single_cell_methods/master_scripts/Compute_FUMA_mean/compute_sumstat_magma.py --h5ad {input} --level {wildcards.lvl} --out {params.outdir};
        """


rule FUMA_celltype:
    input: 
        scrna=os.path.join(config["base_dir"], "Processed_scRNA/data/magma/{id}/{lvl}/", "means_cell_log_counts_pM.tsv"),
        magma=os.path.join(config["magma_dir"], "{GWAS}_protein_coding_ensemble_magma.genes.raw") 
    output:
        os.path.join(config["fuma_out"], "{lvl}/{GWAS}/{id}_magma.gsa.out.rmComment")
    params:
        magma=config["magma_executable"],
        outdir=os.path.join(config["fuma_out"], "{lvl}/{GWAS}"),
	out_prefix=os.path.join(config["fuma_out"], "{lvl}/{GWAS}/{id}_magma")
    benchmark:
        os.path.join(config["fuma_out"],"benchmarks/fuma_celltype_{id}_{lvl}_{GWAS}.tsv")
    shell:
       """
	if [ ! -d {params.outdir} ]
	then
	mkdir -p {params.outdir}
	fi
       {params.magma} --gene-results {input.magma} --gene-covar {input.scrna} --model condition-hide=Average direction=greater --out {params.out_prefix};  
        grep -v "#" {params.out_prefix}.gsa.out > {params.out_prefix}.gsa.out.rmComment
       """


