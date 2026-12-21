#!/usr/bin/env Rscript
# Build the gene-level expected-count matrix and RNA-seq sample metadata used by
# R/01_prepare_counts_metadata.R.
#
# Inputs:
#   --expr_xlsx  RSEM expected counts; first column `gene_id` (ENSG...._SYMBOL),
#                remaining columns are samples (GEO: GSE344573).
#   --meta_xlsx  Sample sheet with an `Analysis` column (rows == "RNASeq" are kept)
#                and the sample identifier (`GENEID`) in the first column.
# Outputs (in --outdir): data_gene_symbol_avg.rds, meta_rnaseq.rds
#
# Example:
#   Rscript --vanilla R/00_build_inputs.R \
#     --expr_xlsx MASTER_RNA_SEQ.xlsx --meta_xlsx UMD_Lung_NexGenList.xlsx \
#     --outdir inputs/rnaseq

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

get_arg <- function(flag, default) {
  a <- commandArgs(trailingOnly = TRUE)
  i <- match(flag, a)
  if (is.na(i) || i == length(a)) default else a[[i + 1L]]
}

expr_xlsx <- get_arg("--expr_xlsx", "MASTER_RNA_SEQ.xlsx")
meta_xlsx <- get_arg("--meta_xlsx", "UMD_Lung_NexGenList.xlsx")
outdir <- get_arg("--outdir", file.path("inputs", "rnaseq"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dt <- as.data.table(read_excel(expr_xlsx))
meta <- as.data.frame(read_excel(meta_xlsx))
meta_rnaseq <- subset(meta, Analysis == "RNASeq")
rownames(meta_rnaseq) <- meta_rnaseq[, 1]

# gene_id format: ENSG00000000003.14_TSPAN6 -> TSPAN6
dt[, Gene_Symbol := sub("^[^_]+_", "", gene_id)]
expr_cols <- setdiff(names(dt), c("gene_id", "Gene_Symbol"))
dt[, (expr_cols) := lapply(.SD, as.numeric), .SDcols = expr_cols]

# Average rows that map to the same gene symbol
expr <- dt[!is.na(Gene_Symbol) & Gene_Symbol != "",
           lapply(.SD, mean, na.rm = TRUE),
           by = Gene_Symbol, .SDcols = expr_cols]
for (cc in expr_cols) set(expr, i = which(is.nan(expr[[cc]])), j = cc, value = NA_real_)
setorder(expr, Gene_Symbol)

expr <- as.data.frame(expr)
rownames(expr) <- expr$Gene_Symbol
expr$Gene_Symbol <- NULL

overlap <- intersect(colnames(expr), meta_rnaseq$GENEID)
cat("Genes:", nrow(expr), " Expression samples:", ncol(expr),
    " Metadata samples:", nrow(meta_rnaseq), " Overlap:", length(overlap), "\n")

saveRDS(expr, file.path(outdir, "data_gene_symbol_avg.rds"))
saveRDS(meta_rnaseq, file.path(outdir, "meta_rnaseq.rds"))
cat("Saved inputs to", outdir, "\n")
