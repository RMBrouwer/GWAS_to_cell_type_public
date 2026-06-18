rule all:
   input:
        expand(os.path.join(config["procGWAS"],"{GWAS}_rare_gene_pval.rds"),GWAS=config["GWAS_input"])

rule reformat_GWAS:
   input:
        os.path.join(config["gwas_reformatted"],"preprocess_{GWAS}.R")
   output:
        os.path.join(config["gwas_reformatted"],"{GWAS}_reformatted")
   params:
        output_dir=config["gwas_reformatted"],
        input_dir=config["gwas_input_dir"],
        ref_dir=config["ref_data_g1000"]
   benchmark:
        "benchmarks/rule_reformat_epic_{GWAS}.tsv"
   conda:
        "R_4.2.1"
   shell:
        """
        R --no-save < {input} --args {wildcards.GWAS} {params.input_dir} {params.output_dir} {params.ref_dir}
        """

rule preprocess_GWAS_part1:
   input:
      os.path.join(config["gwas_reformatted"],"{GWAS}_reformatted")
   params:
      script=os.path.join(config["epic_home"],"scripts/EPIC_preprocess_GWAS_part1.R"),
      name_config=config["name"]
   output:
      os.path.join(config["procGWAS"],"{GWAS}_gwas.formatted.rds")
   resources:
      mem_mb=55000
   threads: 1
   benchmark:
      "benchmarks/rule_epic_preproc_GWAS1_{GWAS}.tsv"
   conda:
      "R_4.2.1"
   shell:
      """
      R --no-save < {params.script} --args {wildcards.GWAS} {params.name_config}
      """


checkpoint preprocess_GWAS_part2:
   input:
      os.path.join(config["procGWAS"],"{GWAS}_gwas.formatted.rds")
   params:
      script=os.path.join(config["epic_home"],"scripts/EPIC_preprocess_GWAS_part2.R"),
      name_config=config["name"]
   output:
      os.path.join(config["procGWAS"],"{GWAS}_prunein_gene_pval.rds"),
      os.path.join(config["procGWAS"],"{GWAS}_rare_gene_pval.rds")
   resources:
      mem_mb=55000
   threads: 1
   benchmark:
      "benchmarks/rule_epic_preproc_GWAS2_{GWAS}.tsv"
   conda:
      "R_4.2.1"
   shell:
      """
      R --no-save < {params.script} --args {wildcards.GWAS} {params.name_config}
      """


