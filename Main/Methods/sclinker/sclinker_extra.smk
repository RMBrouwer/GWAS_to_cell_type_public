import os
import anndata
import pandas as pd 

levels_per_dataset=dict()
all_levels = []
for i in config["input_scRNA"]:
   adata = anndata.read_h5ad(config["scRNA_input_dir"] + "/" + i + "/" + i + ".h5ad",backed='r')
   levels_per_dataset[i]=[col[10:] for col in adata.obs.columns if 'cell_type_level' in col]
   all_levels = all_levels + [ a for a in levels_per_dataset[i] if a not in all_levels ]
 

# result_files_all=[[f"sclinker_out/baselineLD_v2.1/ABC_Road_{{tissue}}/{datasetID}/{{GWAS}}_sclinker_{datasetID}.{lvl}_results.txt" for lvl in levels_per_dataset[datasetID]] for datasetID in levels_per_dataset.keys()]
# new definition of all result files that only does level_2 celltype resolution

result_files_all=[[f"sclinker_out/baselineLD_v2.1/ABC_Road_{{tissue}}/{datasetID}/{{GWAS}}_sclinker_{datasetID}.{lvl}_results.txt" for lvl in ['level_2']] for datasetID in levels_per_dataset.keys()]
result_files_all = [j for i in result_files_all for j in i]


celltypes = adata.obs.cell_type_level_2.unique()
celltypes = [x for x in celltypes if not pd.isna(x)]
celltypes = [x.replace(" ","_").replace("/","-") for x in celltypes]

rule all:
   input:
      [os.path.join(config["sclinker_data"],x) for x in expand(result_files_all,tissue=config["tissue"],GWAS=config["GWAS_input"])]

rule ldsc_regression:
   input:
      script=os.path.join(config["ldsc_path"],"ldsc.py"),
      sumstats=os.path.join(config["GWAS_input_dir"],"{GWAS}.sumstats.gz"),
      annots=expand(os.path.join(config["sclinker_data"],"LD_annotations/{{datasetID}}/{{lvl}}/{ct}/ABC_Road_{{tissue}}.{chr}.l2.ldscore.gz"),chr=config["chrs"], ct=celltypes)
   output: 
      os.path.join(config["sclinker_data"],"sclinker_out/baselineLD_v2.1/ABC_Road_{tissue}/{datasetID}/{lvl}/{ct}/{GWAS}_sumstats.results")   
   params:
      script_params=" --h2 " + os.path.join(config["GWAS_input_dir"],"{GWAS}.sumstats.gz") + " --ref-ld-chr " + os.path.join(config["sclinker_data"],"LD_annotations/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.,") + os.path.join(config["reference_data"],"baselineLD_v2.1_annots/baselineLD.") + " --frqfile-chr " + os.path.join(config["reference_data"],"1000G_Phase3_frq/1000G.EUR.QC.") + " --w-ld-chr " + os.path.join(config["reference_data"],"1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.") + " --overlap-annot --print-coefficients --print-delete-vals --out " + os.path.join(config["sclinker_data"],"sclinker_out/baselineLD_v2.1/ABC_Road_{tissue}/{datasetID}/{lvl}/{ct}/{GWAS}_sumstats") 
   resources:
      mem_mb=4000
   benchmark:
      "benchmarks/rule_ldsc_reg_sclinker_{GWAS}_{datasetID}.{lvl}_{ct}_{tissue}.tsv"
   conda: 
      "ldsc"
   shell:
      """
      python {input.script} {params.script_params} 
      """

rule summarize_per_level:
   input:
      script=os.path.join(config["sclinker_home"],"scripts/extract_results.sh"),
      genescores=os.path.join(config["sclinker_data"],"preprocess_scRNA/{datasetID}/{datasetID}.{lvl}_genescores.csv"),
      file=expand(os.path.join(config["sclinker_data"],"sclinker_out/baselineLD_v2.1/ABC_Road_{{tissue}}/{{datasetID}}/{{lvl}}/{ct}/{{GWAS}}_sumstats.results"), ct=celltypes)
   output:
      file=os.path.join(config["sclinker_data"],"sclinker_out/baselineLD_v2.1/ABC_Road_{tissue}/{datasetID}/{GWAS}_sclinker_{datasetID}.{lvl}_results.txt")
   params:
      inputdir=os.path.join(config["sclinker_data"],"sclinker_out/baselineLD_v2.1/ABC_Road_{tissue}/")
   benchmark:
      "benchmarks/rule_summ_{GWAS}_{datasetID}.{lvl}_{tissue}_{GWAS}.tsv"
   shell:
      """
      {input.script} {input.genescores} {params.inputdir} {wildcards.datasetID} {wildcards.GWAS} {output.file} {wildcards.lvl}
      """
