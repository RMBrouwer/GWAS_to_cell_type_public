import os
import anndata

levels_per_dataset=dict()
all_levels = []

for i in config["input_scRNA"]:
   adata = anndata.read_h5ad(config["scRNA_input_dir"] + "/" + i + "/" + i + ".h5ad",backed='r')
   levels_per_dataset[i]=[col[10:] for col in adata.obs.columns if 'cell_type_level' in col]
   all_levels = all_levels + [ a for a in levels_per_dataset[i] if a not in all_levels ]

# result_files_all=[[f"sclinker_out/baselineLD_v2.1/ABC_Road_{{tissue}}/{datasetID}/{{GWAS}}_sclinker_{datasetID}.{lvl}_results.txt" for lvl in levels_per_dataset[datasetID]] for datasetID in levels_per_dataset.keys()]
# new definition of all result files that only does level_2 celltype resolution

result_files_all=[[f"sclinker_out/baselineLD_v2.1/ABC_Road_{{tissue}}/{datasetID}/{{GWAS}}_sclinker_{datasetID}.{lvl}_results.txt" for lvl in config['levels']] for datasetID in levels_per_dataset.keys()]
result_files_all = [j for i in result_files_all for j in i]

def list_celltypes(datasetID,level):
	adata = anndata.read_h5ad(config["scRNA_input_dir"] + "/" + datasetID + "/" + i + ".h5ad",backed='r')
	cell_type_lvl = "cell_type_" + level
	un = adata.obs[cell_type_lvl].unique()
	outlist = []
	for ct in un:
	   outlist = outlist + [os.path.join(config["sclinker_data"],"tempfiles_{datasetID}.{lvl}/{ct}.txt")]
	return(outlist)

rule all:
   input:
      [os.path.join(config["sclinker_data"],x) for x in expand(result_files_all,tissue=config["tissue"],GWAS=config["GWAS_input"])]



rule preprocess_scRNA_sclinker:
   input:
      script=os.path.join(config["sclinker_home"],"scripts/preprocess_sclinker.py"),
      file=os.path.join(config["scRNA_input_dir"],"{datasetID}/{datasetID}.h5ad")
   params:   
      name="{datasetID}",
      name_config=config["name"]
   benchmark:
      "benchmarks/rule_preprocess_scRNA_sclinker_{datasetID}.tsv"
   output:
      expand(os.path.join(config["sclinker_data"],"preprocess_scRNA/{{datasetID}}/{{datasetID}}.{lvl}_genescores.csv"),lvl=config['levels'])  
   resources:
      mem_mb=20000
   shell: 
      """
      python {input.script} {params.name} {params.name_config} 
      """



rule geneset_per_celltype:
   input:
      os.path.join(config["sclinker_data"],"preprocess_scRNA/{datasetID}/{datasetID}.{lvl}_genescores.csv")
   output:
      lambda wildcards: list_celltypes(f'{wildcards.datasetID},{wildcards.lvl}')
   params:
      script=os.path.join(config["sclinker_home"],"scripts/genescores_per_celltype.do"),
      name_config=config["name"]
   resources:
      mem_mb=1000
   shell:
      """
      {params.script} {wildcards.datasetID} {wildcards.lvl} {params.name_config}
      """	

rule geneset_to_bed:
   input:
      script=os.path.join(config["sclinker_home"],"scripts/geneset_to_bed_sclinker.R"),
      file=os.path.join(config["sclinker_data"],"tempfiles_{datasetID}.{lvl}/{ct}.txt")
   output:
      bedfile1=os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.bed")
   params:
      Rscriptdir=config["Rpath"],
      script_params="--genescore_dir " + os.path.join(config["sclinker_data"],"tempfiles_{datasetID}.{lvl}") + " --bed_dir " + os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}") + " --annot_name {ct} --enhancer {tissue} --reference_dir " + config["reference_data"] + " --scripts_dir " + os.path.join(config["sclinker_home"],"scripts")
   resources:
      mem_mb=3000
   benchmark:
      "benchmarks/rule_geneset_to_bed_sclinker_{datasetID}.{lvl}_{ct}_{tissue}.tsv"
   shell:
      """
      {params.Rscriptdir}/Rscript {input.script} {params.script_params}
      """

rule clean_bed:
   input:
      script=os.path.join(config["sclinker_home"],"scripts/clean_bed.sh"),
      bedfile1=os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.bed")
   params:
      dir=os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}/{ct}")
   output:
      os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}_bed_cleaned.touch")
   resources:
      mem_mb=1000
   benchmark:
      "benchmarks/rule_clean_bed_sclinker_{datasetID}.{lvl}_{ct}_{tissue}.tsv"
   shell:
      """
      bash {input.script} {wildcards.tissue} {params.dir}
      """

rule bed_to_annot:
   input:
      script=os.path.join(config["sclinker_home"],"scripts/bedgraph_to_annot.py"),
      cleaned=os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}_bed_cleaned.touch"),
      file=os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.bed")
   output:
      os.path.join(config["sclinker_data"],"LD_annotations/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.{chr}.annot.gz")
   params:
      script_params="--bedname ABC_Road_{tissue} --bedfile_path " + os.path.join(config["sclinker_data"],"bedfiles/{datasetID}/{lvl}/{ct}") + " --bimfile_path " + os.path.join(config["reference_data"],"1000G_EUR_Phase3_plink") + " --annot_path " + os.path.join(config["sclinker_data"],"LD_annotations/{datasetID}/{lvl}/{ct}")
   resources:
      mem_mb=1000
   benchmark:
      "benchmarks/rule_bed_to_annot_sclinker_{datasetID}.{lvl}_{ct}_{tissue}_{chr}.tsv"
   conda: 
      "ldsc"
   shell:
      """
      python {input.script} {params.script_params}
      """

rule annot_to_ldscore:
   input:
      script=os.path.join(config["ldsc_path"],"ldsc.py"),
      file=os.path.join(config["sclinker_data"],"LD_annotations/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.{chr}.annot.gz")
   output:
      os.path.join(config["sclinker_data"],"LD_annotations/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.{chr}.l2.ldscore.gz")
   params:
      script_params=" --bfile " + os.path.join(config["reference_data"],"1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}") + " --l2 --ld-wind-cm 1 --yes-really --annot " + os.path.join(config["sclinker_data"],"LD_annotations/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.{chr}.annot.gz") + " --print-snps " + os.path.join(config["reference_data"],"baseline_v2.1_snplists/snplist_chrom{chr}") + " --out " + os.path.join(config["sclinker_data"],"LD_annotations/{datasetID}/{lvl}/{ct}/ABC_Road_{tissue}.{chr}")
   conda:
      "ldsc"
   resources:
      mem_mb=3000
   benchmark:
      "benchmarks/rule_annot_to_ldscore_{datasetID}.{lvl}_{ct}_{tissue}.{chr}.tsv"
   shell:
      """
      python {input.script} {params.script_params}
      """

rule ldsc_regression:
   input:
      script=os.path.join(config["ldsc_path"],"ldsc.py"),
      sumstats=os.path.join(config["GWAS_input_dir"],"{GWAS}.sumstats.gz"),
      annots=expand(os.path.join(config["sclinker_data"],"LD_annotations/{{datasetID}}/{{lvl}}/{{ct}}/ABC_Road_{{tissue}}.{chr}.l2.ldscore.gz"),chr=config["chrs"])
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
      file=dynamic(os.path.join(config["sclinker_data"],"sclinker_out/baselineLD_v2.1/ABC_Road_{tissue}/{datasetID}/{lvl}/{ct}/{GWAS}_sumstats.results"))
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
