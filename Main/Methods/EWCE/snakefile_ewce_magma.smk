import os

result_files_all = [[[f"magma/spec_top10/{dataset_id}/{lvl}/{GWAS}_spec_top10_magma.gsa.out.rmComment" for dataset_id in config["scrnas"]] for lvl in config['levels']] for GWAS in config['traits']]
result_files_all = result_files_all + [[[f"magma/spec_linear/{dataset_id}/{lvl}/{GWAS}_spec_linear_magma.gsa.out.rmComment" for dataset_id in config["scrnas"]] for lvl in config['levels']] for GWAS in config['traits']]
for remove_brackets in range(2):
   result_files_all = [j for i in result_files_all for j in i]
print(result_files_all)

rule all:
    input:
        [os.path.join(config["ewce_out"], x) for x in result_files_all]

# extra rule added for preprocessing: additional filtering on protein coding genes and removing genes with very little variability

rule run_pre_ewce:
    input:
        h5ad = os.path.join(config["scrna_dir"],"{dataset_id}/{dataset_id}.h5ad")
    output:
        os.path.join(config["scrna_dir"],"{dataset_id}/{dataset_id}.{lvl}.filtered_protein_coding_aov.h5ad")
    params:
        scriptdir = config["scriptdir"]
    benchmark:
        os.path.join(config["ewce_out"],"benchmarks/run_pre_ewce_{dataset_id}.{lvl}.tsv")
    resources:
        mem_mb=112000
    shell:
        """
        python {params.scriptdir}/filter_h5ad_protein_coding_anova.py --h5ad {input.h5ad} --level {wildcards.lvl}
        """      
rule run_ewce:
    input:
        h5ad = os.path.join(config["scrna_dir"],"{dataset_id}/{dataset_id}.{lvl}.filtered_protein_coding_aov.h5ad")
    output:
        os.path.join(config["ewce_out"],"{dataset_id}_ensemble_{lvl}.rda")
    params:
        outdir = config["ewce_out"],
        scriptdir = config["scriptdir"],
        file_prefix = "{dataset_id}_ensemble"
    resources:
        mem_mb=56000
    benchmark:
        os.path.join(config["ewce_out"],"benchmarks/run_preprocess_scRNA_ewce_{dataset_id}.{lvl}.tsv")
    conda:
       "R_with_python"
    shell:
        """
        Rscript {params.scriptdir}/process_scrna_ewce.R --h5ad {input.h5ad} --level {wildcards.lvl} --outdir {params.outdir} --file_prefix {params.file_prefix} 
        """


rule post_ewce:
   input: 
      os.path.join(config["ewce_out"],"{dataset_id}_ensemble_{lvl}.rda")
   output:
      os.path.join(config["ewce_out"],"{dataset_id}.{lvl}_spec_ewce_linear.tsv"),
      os.path.join(config["ewce_out"],"{dataset_id}.{lvl}_mean_ewce_linear.tsv")
   params:
      scriptdir = config["scriptdir"],
      outdir = config["ewce_out"]
   benchmark:
      os.path.join(config["ewce_out"],"benchmarks/run_post_ewce_{dataset_id}.{lvl}.tsv")
   conda:
      "R_with_python"
   shell:
      """
      Rscript {params.scriptdir}/process_ewce.R --infile {input} --outdir {params.outdir} --level {wildcards.lvl} --dataset {wildcards.dataset_id} 
      """   


# This rule creates the top 10 specificity genes - originally for all genes (not just protein coding genes)

rule create_spec_top10:
    input:
        os.path.join(config["ewce_out"],"{dataset_id}.{lvl}_spec_ewce_linear.tsv")
    output:
        os.path.join(config["ewce_out"],"magma/{dataset_id}/{lvl}/genelists/spec_ewce_top10.txt")
    params:
      	scriptdir = config["scriptdir"],
      	outdir_magma = os.path.join(config["ewce_out"],"magma/{dataset_id}/{lvl}/genelists/"),
    	outdir_ldsc = os.path.join(config["ldsc_dir"],"spec_ewce/{dataset_id}/{lvl}/genelists/")
    benchmark:
        os.path.join(config["ewce_out"],"benchmarks/run_create_spec_top10_ewce_{dataset_id}.{lvl}.tsv")
    conda:
       "R_with_python"
    shell:
       """
       mkdir -p {params.outdir_magma} {params.outdir_ldsc}
       python {params.scriptdir}/post_process_spec_ewce.py --spec_linear {input} --outdir_magma {params.outdir_magma} --outdir_ldsc {params.outdir_ldsc}
       """


rule magma_spec_linear:
    input:
        gene_results = os.path.join(config["magma_dir"], "{GWAS}_protein_coding_ensemble_magma.genes.raw"),        
        gene_covar = os.path.join(config["ewce_out"],"{dataset_id}.{lvl}_spec_ewce_linear.tsv")
    output:
        os.path.join(config["ewce_out"], "magma/spec_linear/{dataset_id}/{lvl}/{GWAS}_spec_linear_magma.gsa.out.rmComment")
    params:
        magma_executable = config["magma_executable"],
        out_prefix = config["ewce_out"] + "/magma/spec_linear/{dataset_id}/{lvl}/{GWAS}_spec_linear_magma"
    benchmark:
        os.path.join(config["ewce_out"],"benchmarks/run_magma_spec_lin_ewce_{GWAS}.{dataset_id}.{lvl}.tsv")
    shell:
        """
        {params.magma_executable} --gene-results {input.gene_results} --gene-covar {input.gene_covar} --model direction=greater --out {params.out_prefix};
        grep -v "#" {params.out_prefix}.gsa.out > {params.out_prefix}.gsa.out.rmComment
        """

rule magma_spec_top10:
    input:
        gene_results = os.path.join(config["magma_dir"], "{GWAS}_protein_coding_ensemble_magma.genes.raw"),
        gene_covar = os.path.join(config["ewce_out"], "magma/{dataset_id}/{lvl}/genelists/spec_ewce_top10.txt")
    output:	
        os.path.join(config["ewce_out"], "magma/spec_top10/{dataset_id}/{lvl}/{GWAS}_spec_top10_magma.gsa.out.rmComment")
    params:
        magma_executable = config["magma_executable"],
        out_prefix = config["ewce_out"] + "/magma/spec_top10/{dataset_id}/{lvl}/{GWAS}_spec_top10_magma"
    benchmark:
        os.path.join(config["ewce_out"],"benchmarks/run_magma_spec_top10_ewce_{GWAS}.{dataset_id}.{lvl}.tsv")
    shell:
        """
        {params.magma_executable} --gene-results {input.gene_results} --set-annot {input.gene_covar} --out {params.out_prefix};
        grep -v "#" {params.out_prefix}.gsa.out > {params.out_prefix}.gsa.out.rmComment
        """


