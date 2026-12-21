#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Package 'data.table' is required.")
  library(data.table)
})

parse_args <- function(x) {
  args <- list(
    project_dir = ".",
    result_dir = "results/rnaseq_cpg_deseq2",
    outdir = "results/rnaseq_cpg_deseq2/final_summary"
  )
  i <- 1L
  while (i <= length(x)) {
    if (startsWith(x[[i]], "--")) {
      key <- sub("^--", "", x[[i]])
      if (i == length(x) || startsWith(x[[i + 1L]], "--")) {
        args[[key]] <- "TRUE"
        i <- i + 1L
      } else {
        args[[key]] <- x[[i + 1L]]
        i <- i + 2L
      }
    } else {
      i <- i + 1L
    }
  }
  args
}

safe_read <- function(f) {
  dt <- tryCatch(fread(f), error = function(e) data.table())
  if (nrow(dt) == 0 && ncol(dt) == 0) return(NULL)
  dt[, source_file := basename(f)]
  dt
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
project_dir <- normalizePath(args$project_dir, mustWork = FALSE)
result_dir <- if (grepl("^/", args$result_dir)) args$result_dir else file.path(project_dir, args$result_dir)
outdir <- if (grepl("^/", args$outdir)) args$outdir else file.path(project_dir, args$outdir)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

message("Collecting key results")
message("Result directory: ", result_dir)
message("Output directory: ", outdir)

deseq_files <- Sys.glob(file.path(result_dir, "DESeq2", "*.DESeq2_results.tsv"))
gsea_files <- Sys.glob(file.path(result_dir, "GSEA", "*.GSEA_fgsea.tsv"))

summary_items <- list()

if (length(deseq_files) > 0) {
  de_list <- lapply(deseq_files, safe_read)
  de_list <- de_list[!vapply(de_list, is.null, logical(1))]

  if (length(de_list) > 0) {
    de_all <- rbindlist(de_list, use.names = TRUE, fill = TRUE)

    if (!("analysis" %in% names(de_all))) {
      de_all[, analysis := sub("\\.DESeq2_results\\.tsv$", "", source_file)]
    }

    fwrite(de_all, file.path(outdir, "all_DESeq2_results_combined.tsv.gz"), sep = "\t")

    if (all(c("padj", "log2FoldChange") %in% names(de_all))) {
      sig <- de_all[!is.na(padj) & padj < 0.05]
      if (nrow(sig) > 0) {
        sig[, abs_log2FoldChange_for_order := abs(log2FoldChange)]
        setorder(sig, analysis, padj, -abs_log2FoldChange_for_order)
        sig[, abs_log2FoldChange_for_order := NULL]
      }
      fwrite(sig, file.path(outdir, "all_DESeq2_significant_padj_lt_0.05.tsv"), sep = "\t")
    } else {
      fwrite(data.table(), file.path(outdir, "all_DESeq2_significant_padj_lt_0.05.tsv"), sep = "\t")
    }

    target <- c(
      "CYP1A1", "CYP1B1", "AHR", "AHRR", "ARNT", "NQO1", "ALDH3A1",
      "GSTM1", "GSTP1", "GSTA1", "GSTA2", "GSTA4", "NFE2L2", "KEAP1",
      "HMOX1", "GCLC", "GCLM", "TNF", "IL1B", "IL6", "CXCL8", "PTGS2"
    )

    if ("Gene_Symbol" %in% names(de_all)) {
      fwrite(de_all[Gene_Symbol %in% target], file.path(outdir, "target_gene_DESeq2_results.tsv"), sep = "\t")
    } else {
      fwrite(data.table(), file.path(outdir, "target_gene_DESeq2_results.tsv"), sep = "\t")
    }

    if (all(c("analysis", "pvalue") %in% names(de_all))) {
      top_by_analysis <- de_all[!is.na(pvalue)][order(analysis, padj, pvalue), head(.SD, 50), by = analysis]
      fwrite(top_by_analysis, file.path(outdir, "top50_genes_per_DESeq2_analysis.tsv"), sep = "\t")
    }

    summary_items[[length(summary_items) + 1L]] <- data.table(
      section = "DESeq2",
      item = "n_result_files",
      value = length(deseq_files)
    )
    summary_items[[length(summary_items) + 1L]] <- data.table(
      section = "DESeq2",
      item = "n_rows_combined",
      value = nrow(de_all)
    )
  }
} else {
  message("No DESeq2 result files found.")
}

if (length(gsea_files) > 0) {
  gsea_list <- lapply(gsea_files, safe_read)
  gsea_list <- gsea_list[!vapply(gsea_list, is.null, logical(1))]

  if (length(gsea_list) > 0) {
    gsea_all <- rbindlist(lapply(seq_along(gsea_list), function(i) {
      dt <- gsea_list[[i]]
      if (!("analysis" %in% names(dt))) {
        dt[, analysis := sub("\\.GSEA_fgsea\\.tsv$", "", source_file)]
      }
      dt
    }), use.names = TRUE, fill = TRUE)

    if (all(c("analysis", "padj", "NES") %in% names(gsea_all))) {
      gsea_all[, abs_NES_for_order := abs(NES)]
      setorder(gsea_all, analysis, padj, -abs_NES_for_order)
      gsea_all[, abs_NES_for_order := NULL]
    } else if ("analysis" %in% names(gsea_all)) {
      setorder(gsea_all, analysis)
    }

    fwrite(gsea_all, file.path(outdir, "all_GSEA_results_combined.tsv"), sep = "\t")

    if ("pathway" %in% names(gsea_all)) {
      key <- gsea_all[grepl("AHR|CYP|XENOBIOTIC|NRF2|NFE2L2|OXIDATIVE|INFLAM|TNFA|NFKB|TOBACCO", pathway, ignore.case = TRUE)]
      fwrite(key, file.path(outdir, "key_detox_smoking_inflammation_GSEA_results.tsv"), sep = "\t")
    } else {
      fwrite(data.table(), file.path(outdir, "key_detox_smoking_inflammation_GSEA_results.tsv"), sep = "\t")
    }

    summary_items[[length(summary_items) + 1L]] <- data.table(
      section = "GSEA",
      item = "n_result_files",
      value = length(gsea_files)
    )
    summary_items[[length(summary_items) + 1L]] <- data.table(
      section = "GSEA",
      item = "n_rows_combined",
      value = nrow(gsea_all)
    )
  }
} else {
  message("No GSEA result files found.")
}

module_files <- c(
  file.path(result_dir, "module_scores", "module_score_vs_CPG_spearman_tumors.tsv"),
  file.path(result_dir, "module_scores", "module_score_linear_models_tumors.tsv"),
  file.path(result_dir, "module_scores", "sample_module_scores.tsv"),
  file.path(result_dir, "module_scores", "smoking_like_signature_scores.tsv"),
  file.path(result_dir, "module_scores", "module_gene_coverage.tsv")
)
for (mf in module_files[file.exists(module_files)]) {
  file.copy(mf, file.path(outdir, basename(mf)), overwrite = TRUE)
}

qc_files <- c(
  file.path(result_dir, "QC", "analysis_input_summary.tsv"),
  file.path(result_dir, "QC", "DESeq2_analysis_summary.tsv"),
  file.path(result_dir, "QC", "sample_overlap_summary.tsv"),
  file.path(result_dir, "QC", "tissue_smoking_CPG_counts.tsv")
)
for (qf in qc_files[file.exists(qc_files)]) {
  file.copy(qf, file.path(outdir, basename(qf)), overwrite = TRUE)
}

if (length(summary_items) > 0) {
  summary_dt <- rbindlist(summary_items, use.names = TRUE, fill = TRUE)
} else {
  summary_dt <- data.table(section = character(), item = character(), value = numeric())
}
fwrite(summary_dt, file.path(outdir, "final_collection_summary.tsv"), sep = "\t")

cat("Done. Final summary directory:\n")
cat(outdir, "\n")
