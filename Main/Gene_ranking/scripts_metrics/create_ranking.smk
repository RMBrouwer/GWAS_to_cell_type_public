import os
base_dir = "/home/brouwer2/benchmark"

rule all:
    input:
        expand(os.path.join(config["gene_ranking"],"FUMA_cell_typing/{id}/{lvl}/", "means_cell_log_counts_pM.tsv"),id=config["scrnas"], lvl=config["levels"]),
	expand(os.path.join(config["gene_ranking"],"cellex/{id}/{lvl}/{id}.{lvl}.esmu_fmt.csv"),id=config["scrnas"], lvl=config["levels"]),
	expand(os.path.join(config["gene_ranking"],"ewce/{id}/{lvl}/{id}.{lvl}_spec_ewce_linear.tsv"),id=config["scrnas"], lvl=config["levels"]),
	expand(os.path.join(config["gene_ranking"],"epic/{id}/{lvl}/{id}.{lvl}_rpkm.csv"),id=config["scrnas"], lvl=config["levels"]),
	expand(os.path.join(config["gene_ranking"],"sclinker/{id}/{lvl}/{id}.{lvl}_genescores.csv"),id=config["scrnas"], lvl=config["levels"]),
	expand(os.path.join(config["gene_ranking"],"cepo/{id}/{lvl}/{id}.{lvl}_cepo.tsv"),id=config["scrnas"], lvl=config["levels"])	
  
rule compute_sumstats_FUMA_cell_typing:
    input:
        os.path.join(config["input"],"{id}.h5ad")
    output:
        os.path.join(config["gene_ranking"], "FUMA_cell_typing/{id}/{lvl}/", "means_cell_log_counts_pM.tsv")
    params:
        outdir = os.path.join(config["gene_ranking"], "FUMA_cell_typing/{id}/{lvl}"),
	script = os.path.join(config["scriptdir"],"compute_sumstat_magma.py")
    resources:
        mem_mb=10000
    shell:
        """
        python {params.script} --h5ad {input} --level {wildcards.lvl} --out {params.outdir};
        """

rule run_cellex:
    input:
        h5ad = os.path.join(config["input"],"{id}.h5ad")
    output:
        os.path.join(config["gene_ranking"],"cellex/{id}/{lvl}/{id}.{lvl}.esmu_fmt.csv")
    params:
        outdir = os.path.join(config["gene_ranking"],"cellex/{id}/{lvl}"),
        scriptdir = config["scriptdir"]
    resources:
        mem_mb=11000
    conda:
       "cellex"
    shell:
        """
        python {params.scriptdir}/process_cellex.py --h5ad {input.h5ad} --level {wildcards.lvl} --outdir {params.outdir} --cellex_out_prefix {wildcards.id} 
        """

rule run_pre_ewce:
    input:
        h5ad = os.path.join(config["input"],"{id}.h5ad")
    output:
        os.path.join(config["input"],"{id}.{lvl}.filtered_protein_coding_aov.h5ad")
    params:
        scriptdir = config["scriptdir"]
    resources:
        mem_mb=11000
    shell:
        """
        python {params.scriptdir}/filter_h5ad_protein_coding_anova.py --h5ad {input.h5ad} --level {wildcards.lvl}
        """

rule run_ewce:
    input:
        h5ad = os.path.join(config["input"],"{id}.{lvl}.filtered_protein_coding_aov.h5ad")
    output:
        os.path.join(config["gene_ranking"],"ewce/{id}/{lvl}/{id}_ensemble_{lvl}.rda")
    params:
        outdir = os.path.join(config["gene_ranking"],"ewce/{id}/{lvl}"),
        scriptdir = config["scriptdir"],
        file_prefix = "{id}_ensemble"
    resources:
        mem_mb=12000
    conda:
       "R_with_python"
    shell:
        """
        Rscript {params.scriptdir}/process_scrna_ewce.R --h5ad {input.h5ad} --level {wildcards.lvl} --outdir {params.outdir} --file_prefix {params.file_prefix} 
        """


rule post_ewce:
   input: 
      os.path.join(config["gene_ranking"],"ewce/{id}/{lvl}/{id}_ensemble_{lvl}.rda")
   output:
      os.path.join(config["gene_ranking"],"ewce/{id}/{lvl}/{id}.{lvl}_spec_ewce_linear.tsv"),
      os.path.join(config["gene_ranking"],"ewce/{id}/{lvl}/{id}.{lvl}_mean_ewce_linear.tsv")
   params:
      scriptdir = config["scriptdir"],
      outdir = os.path.join(config["gene_ranking"],"ewce/{id}/{lvl}")
   conda:
      "R_with_python"
   shell:
      """
      Rscript {params.scriptdir}/process_ewce.R --infile {input} --outdir {params.outdir} --level {wildcards.lvl} --dataset {wildcards.id} 
      """   


rule preprocess_scRNA_sclinker:
   input:
      script=os.path.join(config["scriptdir"],"preprocess_sclinker.py"),
      file=os.path.join(config["input"],"{id}.h5ad")
   params:   
      name="{id}",
      inputdir=config["input"],
      outputdir=os.path.join(config["gene_ranking"],"sclinker/{id}/{lvl}"),
      levels="{lvl}"
   output:
      os.path.join(config["gene_ranking"],"sclinker/{id}/{lvl}/{id}.{lvl}_genescores.csv")  
   resources:
      mem_mb=10000
   shell: 
      """
      python {input.script} {params.name} {params.inputdir} {params.outputdir} {params.levels}
      """

rule preprocess_scRNA_epic:
   input:
      file=os.path.join(config["input"],"{id}.h5ad")   
   params:   
      inputdir=config["input"],
      epicdir=os.path.join(config["gene_ranking"],"epic/{id}/{lvl}"),
      script=os.path.join(config["scriptdir"],"EPIC_preprocess_scRNA.py")
   output:
      os.path.join(config["gene_ranking"],"epic/{id}/{lvl}/{id}.{lvl}_loc.csv"),
      os.path.join(config["gene_ranking"],"epic/{id}/{lvl}/{id}.{lvl}_rpkm.csv")
   resources:
      mem_mb=10000
   conda:
      "snakemake_scRNA"
   shell: 
      """
      python {params.script} {wildcards.id} {params.inputdir} {params.epicdir}
      """

rule compute_cepo:
    input: 
        h5ad = os.path.join(config["input"],"{id}.h5ad")
    output:
        os.path.join(config["gene_ranking"],"cepo/{id}/{lvl}/{id}.{lvl}_cepo.tsv")
    params:
        outdir = os.path.join(config["gene_ranking"],"cepo/{id}/{lvl}"),
        scriptdir = config["scriptdir"],
    resources:
        mem_mb=12000
    conda:
       "R_CEPO"
    shell:
        """
        Rscript {params.scriptdir}/compute_cepo.R --infile {input.h5ad} --dataset {wildcards.id} --level {wildcards.lvl} --outdir {params.outdir} 
        """




