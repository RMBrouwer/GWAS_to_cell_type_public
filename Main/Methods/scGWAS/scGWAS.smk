import os
import anndata

levels_per_dataset=dict()
all_levels = []
for i in config["input_scRNA"]:
   adata = anndata.read_h5ad(config["scRNA_input_dir"] + "/" + i + "/" + i + ".h5ad",backed='r')
   levels_per_dataset[i]=[col[10:] for col in adata.obs.columns if 'cell_type_level' in col]
   all_levels = all_levels + [ a for a in levels_per_dataset[i] if a not in all_levels ]

# new definition of levels so that we only do a specific one
result_files_all=[[[f"{GWAS}_scRNA_{datasetID}.{lvl}.summary.info.txt" for lvl in config['levels']] for datasetID in levels_per_dataset.keys()] for GWAS in config["GWAS_input"]]
for remove_brackets in range(2):
   result_files_all = [j for i in result_files_all for j in i]


rule all:
   input:
      [os.path.join(config["results_dir"],"summarized/" + x) for x in result_files_all]

rule preprocess_GWAS_scGWAS:
   input:
      file=os.path.join(config["magmadir"],"all_ensemble/{GWAS}_all_ensemble_magma.genes.out")
   params:   
      script=os.path.join(config["scGWAS_home"],"scripts/rename_and_boxcox_GWAS.R"),
      name_config=config["config_name"]
   output:
      os.path.join(config["tempdir"],"processed_GWAS/boxcox/Magma_gene_hist_{GWAS}.pdf"),
      os.path.join(config["scGWAS_data"],"processed_GWAS/boxcox/{GWAS}.magma_boxcox.txt")
   resources:
      mem_mb=1000
   benchmark:
      "benchmarks/rule_preprocess_GWAS_scGWAS_{GWAS}.tsv"
   conda:
      "R_4.2.1"
   shell: 
      """
      R --no-save < {params.script} --args {wildcards.GWAS} {params.name_config} 
      """


rule preprocess_scRNA_scGWAS_step1:
   input:
      os.path.join(config["scRNA_input_dir"],"{datasetID}/{datasetID}.h5ad")      
   params:
      outdir=os.path.join(config["scGWAS_data"],"processed_scRNA/{datasetID}/{lvl}"),
      script=os.path.join(config["scGWAS_home"],"scripts/filter_and_compute_mean.py")
   output:
      os.path.join(config["scGWAS_data"],"processed_scRNA/{datasetID}/{lvl}/means_cell_log_counts_pM_scGWAS.tsv") 
   resources:
      mem_mb=28000
   benchmark:
      "benchmarks/rule_preprocess_scRNA_step1_scGWAS_{datasetID}.{lvl}.tsv"
   shell: 
      """
      if [ ! -d {params.outdir} ]
      then
      mkdir -p {params.outdir} 
      fi
   
 
      python {params.script} --h5ad {input} --level {wildcards.lvl} --outdir {params.outdir};
      """


rule preprocess_scRNA_scGWAS_step2:
   input:
      os.path.join(config["scGWAS_data"],"processed_scRNA/{datasetID}/{lvl}/means_cell_log_counts_pM_scGWAS.tsv")
   params:   
      script=os.path.join(config["scGWAS_home"],"scripts/rename_and_boxcox_scRNA.R"),
      name_config=config["config_name"]
   output:
      os.path.join(config["scGWAS_data"],"processed_scRNA/{datasetID}/{datasetID}.{lvl}.avg"), 
      os.path.join(config["scGWAS_data"],"processed_scRNA/boxcox/{datasetID}.{lvl}.avg_boxcox.txt")
   resources:
      mem_mb=1000
   benchmark:
      "benchmarks/rule_preprocess_scRNA_step2_scGWAS_{datasetID}.{lvl}.tsv"
   threads: 1
   conda: 
      "R_4.2.1"
   shell: 
      """
      R --no-save < {params.script} --args {wildcards.datasetID} {wildcards.lvl} {params.name_config} 
      """


rule create_scGWAS_config:
   input:
   output:
      os.path.join(config["tempdir"],"configure.{GWAS}.{datasetID}.{lvl}")
   resources:
      mem_mb=100
   benchmark:
      "benchmarks/rule_create_scGWAS_config_configure.{GWAS}.{datasetID}.{lvl}.tsv"
   params:
      GWAS_boxcox=os.path.join(config["scGWAS_data"],"processed_GWAS/boxcox/{GWAS}.magma_boxcox.txt"),
      scRNA_boxcox=os.path.join(config["scGWAS_data"],"processed_scRNA/boxcox/{datasetID}.{lvl}.avg_boxcox.txt"),
      scriptbase=os.path.join(config["scGWAS_home"],"scripts/defaults_config"),
      network_file=os.path.join(config["reference_data"],"PathwayCommons12.All.hgnc.exPCDHA.MHC.NCBI37.tsv"),
      excl_file=os.path.join(config["reference_data"],"HSIAO_HOUSEKEEPING_GENES_new.txt"),
      outfile=os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}"),
      outdir=os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}")
   shell:
      """
      cat {params.scriptbase} > {output}
      echo "gwas_node_file={params.GWAS_boxcox}" >> {output}
      echo "scrn_expr_file={params.scRNA_boxcox}" >> {output}
      echo "outfile={params.outfile}" >> {output}
      echo "exclude_genes_file={params.excl_file}" >> {output}
      echo "network_file={params.network_file}" >> {output}
      if [ ! -d {params.outdir} ]
      then
      mkdir -p {params.outdir}
      fi
      """

rule run_scGWAS:
   input:
      gwas=os.path.join(config["scGWAS_data"],"processed_GWAS/boxcox/{GWAS}.magma_boxcox.txt"),
      scRNA=os.path.join(config["scGWAS_data"],"processed_scRNA/boxcox/{datasetID}.{lvl}.avg_boxcox.txt"),
      configfile=os.path.join(config["tempdir"],"configure.{GWAS}.{datasetID}.{lvl}")
   output:
      os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}..shared_genes.scores.calibration.txt"),
      os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}.combined-z.txt"),
      os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}.all.random_modules.txt"),
      out_done=os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}.all_done.txt")
   params:
      script=os.path.join(config["scGWAS_home"],"scripts/scGWAS_r1.jar"),
   resources:
      mem_mb=7000
   benchmark:
      "benchmarks/rule_run_scGWAS_{GWAS}_scRNA_{datasetID}.{lvl}.tsv"
   conda:
      "java_17"
   shell:
      """
      java -jar {params.script} {input.configfile} 
      touch {output.out_done}
      """

rule gather:
   input: 
      os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}..shared_genes.scores.calibration.txt"),
      os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}.combined-z.txt"),
      os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}.all.random_modules.txt"),
      out_done=os.path.join(config["scGWAS_data"],"scGWAS_out/{datasetID}/{GWAS}_scRNA_{datasetID}.{lvl}.all_done.txt")
   output:
      os.path.join(config["results_dir"],"summarized/{GWAS}_scRNA_{datasetID}.{lvl}.summary.info.txt")
   params:
      script=os.path.join(config["scGWAS_home"],"scripts/define_sig.R"),
      config_name=config["config_name"]
   benchmark:
      "benchmarks/rule_gather_scGWAS_{GWAS}_scRNA_{datasetID}.{lvl}.tsv"
   conda:
      "R_4.2.1"
   shell:
      """
      R --no-save < {params.script} --args {wildcards.GWAS} {wildcards.datasetID} {wildcards.lvl} {params.config_name}
      """


