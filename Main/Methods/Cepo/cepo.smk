

import os

rule all:
   input: 
     expand(os.path.join(config["cepo_out"],"baselineLD_v1.1/results/{id}/{GWAS}_sclinker_{id}.{lvl}_results.txt"),id=config["input_scRNA"],GWAS=config["GWAS_input"],lvl=config["levels"])


def get_cts(wildcards):
   ctsfiles=checkpoints.create_genesets_cepo.get(**wildcards).output[0]
   cts, = glob_wildcards(ctsfiles,"{ct}.txt")
   return expand(os.path.join(ctsfiles,"{ct}.txt"),ct=cts)

def get_final_files_cts(wildcards):
   ctsfiles = checkpoints.create_genesets_cepo.get(**wildcards).output[0]
   cts, = glob_wildcards(ctsfiles,"{ct}.txt")
   return expand(os.path.join(config["cepo_out"],"baselineLD_v1.1/{{id}}/{{lvl}}/{ct}/{{GWAS}}_sumstats.results"),ct=cts)


rule compute_cepo:
    input: 
        h5ad = os.path.join(config["scRNA_input_dir"],"{id}/{id}.h5ad")
    output:
        os.path.join(config["cepo_out"],"metrics/{id}/{lvl}/{id}.{lvl}_cepo_filtered.tsv")
    params:
        outdir = os.path.join(config["cepo_out"],"metrics/{id}/{lvl}"),
        scriptdir = config["scriptdir"],
    resources:
        mem_mb=128000
    benchmark:
        os.path.join(config["cepo_out"],"benchmarks/rule_compute_cepo_{id}.{lvl}.tsv")
    conda:
       "R_CEPO"
    shell:
        """
        Rscript {params.scriptdir}/compute_cepo.R --infile {input.h5ad} --dataset {wildcards.id} --level {wildcards.lvl} --outdir {params.outdir} 
        """

checkpoint create_genesets_cepo:
   input:
      file=os.path.join(config["cepo_out"],"metrics/{id}/{lvl}/{id}.{lvl}_cepo_filtered.tsv")
   output: 
      directory(os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists"))
   params:
      script=os.path.join(config["scriptdir"],"post_process_cepo_top10.py")
   benchmark:
      os.path.join(config["cepo_out"],"benchmarks/rule_create_genesets_cepo_{id}.{lvl}.tsv")
   shell:
      """
      python {params.script} --cepo_input {input.file} --outdir_ldsc {output}
      """

rule geneset_to_bed_cepo:
   input:
      get_cts
   output:
      os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists/{ct}.bed")
   params:
      script=os.path.join(config["scriptdir"],"genelist_continuous_to_bed.R"),
      infile=os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists/{ct}.txt"),
      gene_coords=os.path.join(config["reference_data"],"gene_locations/all_ensmbl_genes_coord.txt"),
      outdir=os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists")
   conda:
      "R_CEPO"
   benchmark:
      os.path.join(config["cepo_out"],"benchmarks/rule_geneset_to_bed_{id}.{lvl}_{ct}.tsv")
   shell:
      """
      Rscript {params.script} {params.infile} {params.gene_coords} 100 {params.outdir}
      """

rule clean_bed_cepo:
      input:
        file=os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists/{ct}.bed")
      output:
        os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists/{ct}.cleaned_bed.touch")
      params:
        script=os.path.join(config["scriptdir"],"clean_bed.sh"),
        dir=os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists")
      benchmark:
         os.path.join(config["cepo_out"],"benchmarks/rule_clean_bed_{id}.{lvl}.{ct}.tsv")
      shell:
         """
         ./{params.script} {input.file} {dir}
         """ 

rule bed_to_annot:
      input:
        os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists/{ct}.cleaned_bed.touch")
      output:
        os.path.join(config["cepo_out"],"LD_annotations/{id}/{lvl}/{ct}/{ct}.{chr}.annot.gz")
      params:
        script=os.path.join(config["ldsc_path"],"make_annot.py"),
        chr= lambda wildcards: '{chr}',
        params=" --bed-file " + os.path.join(config["cepo_out"],"ldsc_genesets/{id}/{lvl}/genelists/{ct}.bed") + " --bimfile " + os.path.join(config["reference_data"],"1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}.bim") + " --annot " + os.path.join(config["cepo_out"],"LD_annotations/{id}/{lvl}/{ct}/{ct}.{chr}.annot.gz")
      benchmark:
        os.path.join(config["cepo_out"],"benchmarks/rule_bed_to_annot_{id}.{lvl}_{ct}.{chr}.tsv")
      conda:
        "ldsc"
      shell:
        """
        python {params.script} {params.params}
        """

rule annot_to_ldscore:
      input:
        os.path.join(config["cepo_out"],"LD_annotations/{id}/{lvl}/{ct}/{ct}.{chr}.annot.gz")
      output:
        os.path.join(config["cepo_out"],"LD_annotations/{id}/{lvl}/{ct}/{ct}.{chr}.ldscores.gz")
      params:
        script=os.path.join(config["ldsc_path"],"ldsc.py"),
        params=" --bfile " + os.path.join(config["reference_data"],"1000G_EUR_Phase3_plink/1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}") + " --l2 --ld-wind-cm 1 --yes-really --annot " + os.path.join(config["cepo_out"],"LD_annotations/{id}/{lvl}/{ct}/{ct}.{chr}.annot.gz") + " --print-snps " + os.path.join(config["reference_data"],"1000G_EUR_Phase3_plink_ldscores_snplist/snplist_chrom${chr}") + " --out " + os.path.join(config["cepo_out"],"LD_annotations/{id}/{lvl}/{ct}/{ct}.{chr}.") 
      conda:
        "ldsc"
      benchmark:
        os.path.join(config["cepo_out"],"benchmarks/rule_annot_to_ldscore_{id}.{lvl}_{ct}.{chr}.tsv")
      shell:
        """
        python {params.script} {params.params}
        """

rule ldsc_regression:
      input:
        expand(os.path.join(config["cepo_out"],"LD_annotations/{{id}}/{{lvl}}/{{ct}}/{{ct}}.{chr}.ldscores.gz"),chr=config["chrs"]),
        sumstats=os.path.join(config["GWAS_input_dir"],"{GWAS}.sumstats.gz")
      output: 
         os.path.join(config["cepo_out"],"baselineLD_v1.1/{id}/{lvl}/{ct}/{GWAS}_sumstats.results")
      params:
         params=" --h2 " + os.path.join(config["GWAS_input_dir"],"{GWAS}.sumstats.gz") + " --ref-ld-chr " + os.path.join(config["cepo_out"],"LD_annotations/{id}/{lvl}/{ct}/{ct}.,") + os.path.join(config["reference_data"],"LDSCORE/1000G_Phase3_baselineLD_ldscores/baselineLD.") + " --frqfile-chr " + os.path.join(config["reference_data"],"1000G_Phase3_frq/1000G.EUR.QC.") + " --w-ld-chr " + os.path.join(config["reference_data"],"1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.") + " --overlap-annot --print-coefficients --print-delete-vals --out " + os.path.join(config["cepo_out"],"baselineLD_v1.1/{id}/{lvl}/{GWAS}_sumstats"), 
         script=os.path.join(config["ldsc_path"],"ldsc.py")
      conda:
         "ldsc"
      resources:
         mem_mb=4000
      benchmark:
         os.path.join(config["cepo_out"],"benchmarks/rule_ldsc_reg_cepo_{GWAS}_{id}.{lvl}_{ct}.tsv")
      shell:
        """
        python {params.script} {params.params}
        """


rule summarize_per_level:
   input:
      get_final_files_cts,
      script=os.path.join(config["scriptdir"],"cepo_extract_results.sh"),
      genescorefile=os.path.join(config["cepo_out"],"metrics/{id}/{lvl}/{id}.{lvl}_cepo_filtered.tsv")
   output:
      os.path.join(config["cepo_out"],"baselineLD_v1.1/results/{id}/{GWAS}_sclinker_{id}.{lvl}_results.txt")
   params:
      inputdir=os.path.join(config["cepo_out"],"baselineLD_v1.1/{id}/{lvl}/{GWAS}_sumstats")
   benchmark:
      os.path.join(config["cepo_out"],"benchmarks/rule_summ_{GWAS}_{id}.{lvl}_{GWAS}.tsv")
   shell:
      """
      {input.script} {input.genescorefile} {params.inputdir} {wildcards.id} {wildcards.GWAS} {output} {wildcards.lvl}
      """

