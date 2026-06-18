#!/usr/bin/env Rscript
# ──────────────────────────────────────────────────────────────────────────────
# Convert a "gene + annotations" CSV into BED4 files
# usage:
#   genelist_continuous_to_bed.R  \
#       <genelist> <gene_coords.tsv> <window_kb> <out-dir>
# ──────────────────────────────────────────────────────────────────────────────
# genelist contains a list of genes and continuous annotations (two-column format) to make a bed file format
# script adapted from https://github.com/Share-AL-work/SC-GWAS_GWAS-SC/blob/main/scripts/csv_matrix_to_bed.R


suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Need 4 args: genelist gene_coords.tsv window_kb out_dir\n")
}

genelist_file <- args[1]
coord_tsv  <- args[2]
window_kb  <- as.integer(args[3])
outdir     <- args[4]

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── 1  read files ────────────────────────────────────────────────────────
genelist    <- fread(genelist_file)             # gene, anno1
coords <- fread(coord_tsv)                      # gene, chr, start, end, …

setnames(genelist, 1:2, c("gene","annot"))	 
setnames(coords, 1:4, c("gene","chr","start","end"))

# ± window
if (window_kb > 0) {
  coords[, `:=`(start = pmax(start - window_kb*1000, 0),
                end   = end   + window_kb*1000)]
}

merged <- merge(coords, genelist, by = "gene", all.x = FALSE)

# ── 3  write BED  ────────────────────────────────────────────


bed <- merged[, .(chr,
                    start = pmax(start - 1,0),   # 0‑based
                    end,
                    value = get("annot"))]
  fwrite(bed[value != 0], file = file.path(outdir, gsub(".txt",".bed",basename(genelist_file))),
         sep = "\t", col.names = FALSE)
  cat("✓ wrote", file.path(outdir, gsub(".txt",".bed",basename(genelist_file))), "\n")
