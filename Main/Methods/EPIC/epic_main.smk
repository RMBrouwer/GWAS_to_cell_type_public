import os
import anndata

levels_per_dataset=dict()
all_levels = []
for i in config["input_scRNA"]:
   adata = anndata.read_h5ad(config["scRNA_input_dir"] + "/" + i + "/" + i + ".h5ad",backed='r')
   levels_per_dataset[i]=[col[10:] for col in adata.obs.columns if 'cell_type' in col]
   all_levels = all_levels + [ a for a in levels_per_dataset[i] if a not in all_levels ]


output_of_GWAS=dict()
for i in config["GWAS_input"]:
   output_of_GWAS[i]=["enrichment"]
   with open(os.path.join(config["gwas_reformatted"],i + "_reformatted"),"r") as f:
      header=f.readline().split()
      MAF_index=header.index('MAF')
      sum_low_MAF=0
      while True:
        line = f.readline().split()
        if not line:
           break
        if float(line[MAF_index]) < 0.01:
           sum_low_MAF += 1
   if sum_low_MAF > 10000: 
      output_of_GWAS[i]=output_of_GWAS[i] + ["joint.enrichment"]
   f.close()

print(output_of_GWAS)

result_files_all=[[[[f"{GWAS}_plus_{datasetID}.{lvl}_{enrich}.txt" for lvl in config['levels']] for datasetID in levels_per_dataset.keys()] for enrich in output_of_GWAS[GWAS]] for GWAS in output_of_GWAS.keys()]

for remove_brackets in range(3):
   result_files_all = [j for i in result_files_all for j in i]

rule all:
   input:
      [os.path.join(config["results_dir"],x) for x in result_files_all]

rule preprocess_scRNA_epic:
   input:
      file=os.path.join(config["scRNA_input_dir"],"{datasetID}/{datasetID}.h5ad")
   params:   
      script=os.path.join(config["epic_home"],"scripts/EPIC_preprocess_scRNA.py"),
      name_config=config["name"]
   output:
      expand(os.path.join(config["scrna_path"],"{{datasetID}}/{{datasetID}}.{lvl}_loc.csv"),lvl=config['levels']),
      expand(os.path.join(config["scrna_path"],"{{datasetID}}/{{datasetID}}.{lvl}_rpkm.csv"),lvl=config['levels'])
   resources:
      mem_mb=5000
   benchmark:
     "benchmarks/rule_preprocess_epic_{datasetID}.tsv"
   conda:
      "snakemake_scRNA"
   shell: 
      """
      python {params.script} {wildcards.datasetID} {params.name_config} 
      """


rule link_GWAS_scRNA_part1:
   input:
      os.path.join(config["procGWAS"],"{GWAS}_prunein_gene_pval.rds"),
      os.path.join(config["procGWAS"],"{GWAS}_rare_gene_pval.rds"),
      os.path.join(config["scrna_path"],"{datasetID}/{datasetID}.{lvl}_loc.csv"),
      os.path.join(config["scrna_path"],"{datasetID}/{datasetID}.{lvl}_rpkm.csv")
   output:
      os.path.join(config["tempfiles"],"{GWAS}/{datasetID}/{lvl}/{chr}.done.txt")
   params:
      script=os.path.join(config["epic_home"],"scripts/EPIC_gene_level_association_part1.R"),   
      touchfile=os.path.join(config["tempfiles"],"{GWAS}/{datasetID}/{lvl}/{chr}.done.txt"),
      outdir=os.path.join(config["tempfiles"],"{GWAS}/{datasetID}/{lvl}/{chr}"),
      name_config=config["name"]
   resources:
      mem_mb=15000
   benchmark:
      "benchmarks/rule_epic_link1_{GWAS}.{datasetID}.{lvl}.{chr}.tsv"
   conda:
      "R_4.2.1"
   shell:
      """
      mkdir -p {params.outdir}
      R --no-save < {params.script} --args {wildcards.GWAS} {wildcards.datasetID} {wildcards.chr} {wildcards.lvl} {params.name_config}
      touch {params.touchfile}
      """

ruleorder:
    link_GWAS_scRNA_part2 > link_GWAS_scRNA_part2_joint

# this rule is here just to create the enrichment file - if there is a joint one requested snakemake thinks it needs to run the second one too, but if the first one is finished, the second one is not needed anymore. 

checkpoint link_GWAS_scRNA_part2:
    input: 
       expand(os.path.join(config["tempfiles"],"{{GWAS}}/{{datasetID}}/{{lvl}}/{chr}.done.txt"), chr=config["chrs"])    
    output:
       os.path.join(config["results_dir"],"{GWAS}_plus_{datasetID}.{lvl}_enrichment.rds"),
# the latter is not always created, but the files that should be created are defined in rule all
    params:
      script=os.path.join(config["epic_home"],"scripts/EPIC_celltype_enrichment.R"),
      name_config=config["name"] 
    resources:
      mem_mb=6000
    benchmark:
      "benchmarks/rule_epic_link2_{GWAS}.{datasetID}.{lvl}.tsv"
    conda:
      "R_4.2.1"
    shell:
      """  
      R --no-save < {params.script} --args {wildcards.GWAS} {wildcards.datasetID} {wildcards.lvl} {params.name_config}
      """

rule link_GWAS_scRNA_part2_joint:
    input:
       expand(os.path.join(config["tempfiles"],"{{GWAS}}/{{datasetID}}/{{lvl}}/{chr}.done.txt"), chr=config["chrs"])
    output:
       os.path.join(config["results_dir"],"{GWAS}_plus_{datasetID}.{lvl}_enrichment.rds"),
       os.path.join(config["results_dir"],"{GWAS}_plus_{datasetID}.{lvl}_joint.enrichment.rds")
# the latter is not always created, but the files that should be created are defined in rule all
    params:
      script=os.path.join(config["epic_home"],"scripts/EPIC_celltype_enrichment.R"),
      name_config=config["name"]
    resources:
      mem_mb=5000
    benchmark:
      "benchmarks/rule_epic_link2_{GWAS}.{datasetID}.{lvl}.tsv"
    conda:
      "R_4.2.1"
    shell:
      """
      R --no-save < {params.script} --args {wildcards.GWAS} {wildcards.datasetID} {wildcards.lvl} {params.name_config}
      """

rule rds_to_text:
    input: 
       os.path.join(config["results_dir"],"{GWAS}_plus_{datasetID}.{lvl}_enrichment.rds"),
    output:
       os.path.join(config["results_dir"],"{GWAS}_plus_{datasetID}.{lvl}_enrichment.txt"),
    params:
       script=os.path.join(config["epic_home"],"scripts/EPIC_rds_to_txt.R"),
       name_config=config["name"]
    resources:
       mem_mb=500
    benchmark:
      "benchmarks/rule_epic_rds_to_text_{GWAS}.{datasetID}.{lvl}.tsv"
    conda:
       "R_4.2.1"
    shell:
       """
       R --no-save < {params.script} --args {wildcards.GWAS} {wildcards.datasetID} {wildcards.lvl} {params.name_config}
       """

rule rds_to_text_joint:
    input:
       os.path.join(config["results_dir"],"{GWAS}_plus_{datasetID}.{lvl}_joint.enrichment.rds")
    output:
       os.path.join(config["results_dir"],"{GWAS}_plus_{datasetID}.{lvl}_joint.enrichment.txt")
    params:
       script=os.path.join(config["epic_home"],"scripts/EPIC_joint_rds_to_txt.R"),
       name_config=config["name"]
    resources:
       mem_mb=500
    benchmark:
      "benchmarks/rule_epic_rds_to_text_{GWAS}.{datasetID}.{lvl}.tsv"
    conda:
       "R_4.2.1"
    shell:
       """
       R --no-save < {params.script} --args {wildcards.GWAS} {wildcards.datasetID} {wildcards.lvl} {params.name_config}
       """

