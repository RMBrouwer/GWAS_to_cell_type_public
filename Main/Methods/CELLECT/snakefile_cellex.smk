import os

result_files_all = [[f"{dataset_id}.{lvl}.esmu_fmt.csv" for dataset_id in config["scrnas"]] for lvl in config['levels']] 

for remove_brackets in range(1):
   result_files_all = [j for i in result_files_all for j in i]
print(result_files_all)

rule all:
    input: 
        [os.path.join(config["cellex_out"],x) for x in result_files_all]

rule run_cellex:
    input:
        h5ad = os.path.join(config["scrna_dir"],"{dataset_id}/{dataset_id}.h5ad")
    output:
        os.path.join(config["cellex_out"],"{dataset_id}.{lvl}.esmu_fmt.csv")
    params:
        outdir = config["cellex_out"],
        scriptdir = config["scriptdir"]
    benchmark:
        os.path.join(config["cellex_out"],"benchmarks/run_rule_cellect_{dataset_id}.{lvl}.tsv")
    resources:
        mem_mb=112000
    conda:
       "cellex"
    shell:
        """
        python {params.scriptdir}/process_cellex.py --h5ad {input.h5ad} --level {wildcards.lvl} --outdir {params.outdir} --cellex_out_prefix {wildcards.dataset_id} 
        """


