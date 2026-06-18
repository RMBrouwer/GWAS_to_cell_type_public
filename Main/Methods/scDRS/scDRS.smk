import os
import anndata

levels_per_dataset=dict()
all_levels = []
for i in config["scrnas"]:
   adata = anndata.read_h5ad(config["scRNA_input_dir"] + "/" + i + "/" + i + ".h5ad",backed='r')
   levels_per_dataset[i]=[col[10:] for col in adata.obs.columns if 'cell_type_level' in col]
   all_levels = all_levels + [ a for a in levels_per_dataset[i] if a not in all_levels ]

# new definition of levels so that we only do a specific level
result_files_all=[[[f"{datasetID}/{lvl}/{GWAS}_scDRS_{datasetID}.{lvl}.done.txt" for lvl in config['levels']] for datasetID in levels_per_dataset.keys()] for GWAS in config["GWAS_input"]]
for remove_brackets in range(2):
   result_files_all = [j for i in result_files_all for j in i]

rule all:
   input:
      [os.path.join(config["results_dir"],x) for x in result_files_all]

rule preprocess_magma_scDRS:
   input:
      file=os.path.join(config["magmadir"],"protein_coding_ensemble/{GWAS}_protein_coding_ensemble_magma.genes.out")
   output:
      os.path.join(config["tempdir"],"processed_GWAS/magma/{GWAS}.pval")
   benchmark:
      "benchmarks/rule_preprocess_magma_scDRS_{GWAS}.tsv"
   shell: 
      """
      echo "GENE\t{wildcards.GWAS}" > {output};
      cat {input} | awk 'BEGIN {{OFS="\t"}} {{ if (NR > 1) print $1,$9 }}' >> {output}  
      """

rule mungs_gs:
   input:
      os.path.join(config["tempdir"],"processed_GWAS/magma/{GWAS}.pval")
   output:
      os.path.join(config["tempdir"],"processed_GWAS/magma/{GWAS}.gs")
   conda:
      "scDRS"
   benchmark:
      "benchmarks/rule_munge_gs_scDRS_{GWAS}.tsv"
   shell: 
      """
      scdrs munge-gs --out-file {output} --pval_file {input} --weight zscore --n-max 1000
      """


rule prep_scRNA:
   input:
      os.path.join(config["scRNA_input_dir"],"{datasetID}/{datasetID}.h5ad")
   params:   
      script=os.path.join(config["scDRS_home"],"scripts/process_scrna_scdrs.py"),
      out_dir=os.path.join(config["tempdir"],"processed_scRNA/{datasetID}/")
   output:
      out_h5ad=os.path.join(config["tempdir"],"processed_scRNA/{datasetID}/{datasetID}.{lvl}.h5ad"), 
      out_cov=os.path.join(config["tempdir"],"processed_scRNA/{datasetID}/{datasetID}_{lvl}.cov")
   resources:
      mem_mb=56000
   benchmark:
      "benchmarks/rule_prep_scRNA_scDRS_{datasetID}.{lvl}.tsv"
   shell: 
      """
      if [ ! -d {params.out_dir} ]
      then
      mkdir -p {params.out_dir} 
      fi
      python {params.script} --h5ad {input} --level {wildcards.lvl} --out_h5ad {output.out_h5ad} --out_cov {output.out_cov}
      """

rule scdrs_compute_score:
   input:
      in_h5ad=os.path.join(config["tempdir"],"processed_scRNA/{datasetID}/{datasetID}.{lvl}.h5ad"),
      in_cov=os.path.join(config["tempdir"],"processed_scRNA/{datasetID}/{datasetID}_{lvl}.cov"),
      in_gs=os.path.join(config["tempdir"],"processed_GWAS/magma/{GWAS}.gs")
   params:
      outfolder=os.path.join(config["results_dir"],"{datasetID}/{lvl}")
   output:
      outfullscore=os.path.join(config["results_dir"],"{datasetID}/{lvl}/{GWAS}.full_score.gz"),
      outscore=os.path.join(config["results_dir"],"{datasetID}/{lvl}/{GWAS}.score.gz")
   conda:
      "scDRS"
   benchmark:
      "benchmarks/rule_scdrs_compute_score_{datasetID}.{lvl}_{GWAS}.tsv"
   resources:
      mem_mb=70000
   shell:
      """
      scdrs compute-score --h5ad_file {input.in_h5ad} --h5ad_species human --cov_file {input.in_cov} --gs_file {input.in_gs} --gs_species human --flag_filter_data True --flag_raw_count True --n_ctrl 2500 --flag_return_ctrl_raw_score False --flag_return_ctrl_norm_score True --out_folder {params.outfolder}
      """


rule scDRS_downstream:
   input: 
      in_h5ad=os.path.join(config["tempdir"],"processed_scRNA/{datasetID}/{datasetID}.{lvl}.h5ad"),
      in_score=os.path.join(config["results_dir"],"{datasetID}/{lvl}/{GWAS}.full_score.gz")
   params:
      outfolder=os.path.join(config["results_dir"],"{datasetID}/{lvl}"),
      celltype="cell_type_{lvl}"
   output: 
      os.path.join(config["results_dir"],"{datasetID}/{lvl}/{GWAS}_scDRS_{datasetID}.{lvl}.done.txt")
   conda:
      "scDRS"
   benchmark:
      "benchmarks/rule_scDRS_downstream_{datasetID}.{lvl}_{GWAS}.tsv"
   resources: 
      mem_mb=22000
   shell:
      """
      scdrs perform-downstream --h5ad-file {input.in_h5ad} --score-file {input.in_score} --out-folder {params.outfolder}  --group-analysis {params.celltype} --flag-filter-data True --flag-raw-count True
      touch {output}
      """




