import os

result_files_all = [[[[f"ldsc/spec_top10/baselineLD_v2.1/{datasetID}/{lvl}/{GWAS}_ldsc_sumstats_cts.cell_type_results.txt"] for datasetID in config["scrnas"]] for lvl in config['levels']] for GWAS in config['traits']]
# result_files_all = result_files_all + [[[f"ldsc/spec_linear/{datasetID}/{lvl}/" for datasetID in config["scrnas"]] for lvl in ['level_2']] for GWAS in config['traits']]
for remove_brackets in range(3):
   result_files_all = [j for i in result_files_all for j in i]
print(result_files_all)

rule all:
    input:
        [os.path.join(config["ewce_out"], x) for x in result_files_all]

# for completeness, this rule is included but should not be run if the magma based analyses were already done 

rule run_pre_ewce:
    input:
        h5ad = os.path.join(config["scrna_dir"],"{dataset_id}/{dataset_id}.h5ad")
    output:
        os.path.join(config["scrna_dir"],"{dataset_id}/{dataset_id}.{lvl}.filtered_protein_coding_aov.h5ad")
    params:
        scriptdir = config["scriptdir"]
    benchmark:
        os.path.join(config["cellex_out"],"benchmarks/run_pre_ewce_{dataset_id}.{lvl}.tsv")
    resources:
        mem_mb=112000
    shell:
        """
        python {params.scriptdir}/filter_h5ad_protein_coding_anova.py --h5ad {input.h5ad} --level {wildcards.lvl}
        """      
# for completeness, this rule is included but should not be run if the magma based analyses were already done 

rule run_ewce:
    input:
        h5ad = os.path.join(config["scrna_dir"],"{datasetID}/{datasetID}.{lvl}.filtered_protein_coding_aov.h5ad")
    output:
        os.path.join(config["ewce_out"],"{datasetID}_ensemble_{lvl}.rda")
    params:
        outdir = config["ewce_out"],
        scriptdir = config["scriptdir"],
        file_prefix = "{datasetID}_ensemble"
    resources:
        mem_mb=56000
    benchmark:
        os.path.join(config["ewce_out"],"benchmarks/run_preprocess_scRNA_ewce_{datasetID}.{lvl}.tsv")
    conda:
       "R_with_python"
    shell:
        """
        Rscript {params.scriptdir}/process_scrna_ewce.R --h5ad {input.h5ad} --level {wildcards.lvl} --outdir {params.outdir} --file_prefix {params.file_prefix} 
        """

# for completeness, this rule is included but should not be run if the magma based analyses were already done
rule post_ewce:
   input: 
      os.path.join(config["ewce_out"],"{datasetID}_ensemble_{lvl}.rda")
   output:
      os.path.join(config["ewce_out"],"{datasetID}.{lvl}_spec_ewce_linear.tsv"),
      os.path.join(config["ewce_out"],"{datasetID}.{lvl}_mean_ewce_linear.tsv")
   params:
      scriptdir = config["scriptdir"],
      outdir = config["ewce_out"]
   benchmark:
      os.path.join(config["ewce_out"],"benchmarks/run_post_ewce_{datasetID}.{lvl}.tsv")
   conda:
      "R_with_python"
   shell:
      """
      Rscript {params.scriptdir}/process_ewce.R --infile {input} --outdir {params.outdir} --level {wildcards.lvl} --dataset {wildcards.datasetID} 
      """   

# when magma was run this genelist is already present - if not this part will probably crash
rule create_cell_type_list:
   input:
   output:
      dynamic(os.path.join(config["ldsc_dir"],"spec_ewce/{datasetID}/{lvl}/genelists/{ct}.txt"))
   shell:
      """
      ls {output}
      """

rule create_cell_type_summary_file:
   input:
   output:
      os.path.join(config["ldsc_dir"],"ldcts/{datasetID}.{lvl}.ldcts")
   params:
      script=os.path.join(config["ldsc-seg_home"],"scripts/create_cell_type_file.sh"),
      inputdir=os.path.join(config["ldsc_dir"],"spec_ewce/{datasetID}/{lvl}/genelists"),
      lddir=os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{datasetID}/{lvl}")
   resources:
      mem_mb=1000
   benchmark:
      os.path.join(config["ewce_out"],"benchmarks/run_ewce_cts_summary_ldsc_{datasetID}.{lvl}.tsv")
   shell:
      """
      {params.script} {params.inputdir} {output} {wildcards.datasetID} {params.lddir}
      """


rule genelist_to_annot:
   input:
      os.path.join(config["ldsc_dir"],"spec_ewce/{datasetID}/{lvl}/genelists/{ct}.txt")      
   output:
      os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{datasetID}/{lvl}/{ct}/{ct}.{chr}.annot.gz")
   params:
      chr= lambda wildcards: '{chr}',
      script=os.path.join(config["ldsc_path"],"make_annot.py"),
      script_params=" --gene-set-file " + os.path.join(config["ldsc_dir"],"spec_ewce/{datasetID}/{lvl}/genelists/{ct}.txt") + " --gene-coord-file " + os.path.join(config["reference_data"],"all_ensmbl_genes_coord.txt") + " --windowsize 100000 --bimfile " + os.path.join(config["reference_data"],"1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}.bim") + " --annot " + os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{datasetID}/{lvl}/{ct}/{ct}.{chr}.annot.gz")
   resources:
      mem_mb=1000
   benchmark:
      os.path.join(config["ewce_out"],"benchmarks/run_genelist_to_annot_{datasetID}.{lvl}_{ct}.{chr}.tsv")
   conda: 
      "ldsc"
   shell:
      """
      python {params.script} {params.script_params}
      """

rule annot_to_ldscore:
   input:
      script=os.path.join(config["ldsc_path"],"ldsc.py"),
      file=os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{datasetID}/{lvl}/{ct}/{ct}.{chr}.annot.gz")
   output:
      os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{datasetID}/{lvl}/{ct}/{ct}.{chr}.l2.ldscore.gz"),
   params:
      script_params=" --bfile " + os.path.join(config["reference_data"],"1000G_EUR_Phase3_plink/1000G.EUR.QC.{chr}") + " --l2 --ld-wind-cm 1 --yes-really --thin-annot --annot " + os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{datasetID}/{lvl}/{ct}/{ct}.{chr}.annot.gz") + " --print-snps " + os.path.join(config["reference_data"],"baseline_v2.1_snplists/snplist_chrom{chr}") + " --out " + os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{datasetID}/{lvl}/{ct}/{ct}.{chr}")
   benchmark:
      os.path.join(config["ewce_out"],"benchmarks/run_annot_to_ld_score_{datasetID}.{lvl}_{ct}.{chr}.tsv")
   conda:
      "ldsc"
   resources:
      mem_mb=3000
   shell:
      """
      python {input.script} {params.script_params}
      """


# This is not the most efficient function, since it computes all the cell types sequentially; hopefully, this will not make us lose a lot of time since the chromosomes can be run in parallel. 
 
rule ldsc_regression:
   input:
      script=os.path.join(config["ldsc_path"],"ldsc.py"),
      sumstats=os.path.join(config["ldsc_GWAS_input_dir"],"{GWAS}.sumstats.gz"),
      ldscts=os.path.join(config["ldsc_dir"],"ldcts/{datasetID}.{lvl}.ldcts"),
      annots=dynamic(expand(os.path.join(config["ldsc_dir"],"spec_top10/LD_annotations/{{datasetID}}/{{lvl}}/{{ct}}/{{ct}}.{chr}.l2.ldscore.gz"),chr=config["chrs"]))
   output: 
      os.path.join(config["ldsc_dir"],"spec_top10/baselineLD_v2.1/{datasetID}/{lvl}/{GWAS}_ldsc_sumstats_cts.cell_type_results.txt")   
   params:
      script_params=" --h2-cts " + os.path.join(config["ldsc_GWAS_input_dir"],"{GWAS}.sumstats.gz") + " --ref-ld-chr " + os.path.join(config["reference_data"],"baselineLD_v2.1_annots/baselineLD.") + " --frqfile-chr " + os.path.join(config["reference_data"],"1000G_Phase3_frq/1000G.EUR.QC.") + " --ref-ld-chr-cts " + os.path.join(config["ldsc_dir"],"ldcts/{datasetID}.{lvl}.ldcts") + " --w-ld-chr " + os.path.join(config["reference_data"],"1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.") + " --overlap-annot --print-coefficients --print-delete-vals --out " + os.path.join(config["ldsc_dir"],"spec_top10/baselineLD_v2.1/{datasetID}/{lvl}/{GWAS}_ldsc_sumstats_cts") 
   benchmark:
      os.path.join(config["ewce_out"],"benchmarks/run_ewce_ldsc_regression_{GWAS}_{datasetID}.{lvl}.tsv")
   resources:
      mem_mb=3000
   conda: 
      "ldsc"
   shell:
      """
      python {input.script} {params.script_params} 
      """


