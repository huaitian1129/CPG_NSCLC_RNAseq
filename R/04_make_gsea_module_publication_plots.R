#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# Publication-quality plotting for RNA-seq CPG/DESeq2/GSEA results.
#
# Updates in this version:
#   1) GSEA dot plots are displayed in NES order within each analysis/facet.
#   2) Module-score box plot reports high-vs-low contrast statistics.
#   3) Module-score scatter plots report linear-model R2 and P value.
#   4) Missing/NA smoking-status samples are excluded from smoking-coloured scatter plots by default.
#      Use --keep-missing-smoking to retain them.
#
# Inputs expected under --root:
#   GSEA/*.GSEA_fgsea.tsv
#   module_scores/sample_module_scores.tsv or final_summary/sample_module_scores.tsv
#
# Example:
# Rscript --vanilla R/04_make_gsea_module_publication_plots.R \
#   --root results/rnaseq_cpg_deseq2 \
#   --outdir results/rnaseq_cpg_deseq2/plots_publication

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) return(args[[i + 1]])
  default
}
flag_is_true <- function(flag) flag %in% args

root <- get_arg("--root", "results/rnaseq_cpg_deseq2")
outdir <- get_arg("--outdir", file.path(root, "plots_publication"))
score_col_arg <- get_arg("--score-col", "")
group_col_arg <- get_arg("--group-col", "")
cpg_col_arg <- get_arg("--cpg-col", "")
smoking_col_arg <- get_arg("--smoking-col", "")
top_n <- as.integer(get_arg("--top-n", "20"))
custom_regex <- get_arg(
  "--custom-regex",
  paste(
    c(
      "AHR", "CYP", "NRF2", "NFE2L2", "KEAP1", "ARNT", "XENOBIOTIC",
      "DETOX", "SMOK", "TOBACCO", "INFLAM", "TNF", "IL6", "INTERFERON",
      "NF.KB", "NFKB", "OXIDATIVE", "ROS", "P450", "GST", "UGT", "AKR",
      "ALDH", "NQO1"
    ),
    collapse = "|"
  )
)
make_png <- !flag_is_true("--no-png")
drop_missing_smoking <- !flag_is_true("--keep-missing-smoking")
show_spearman <- !flag_is_true("--no-spearman")

plot_dir <- file.path(outdir, "GSEA_dotplots")
module_dir <- file.path(outdir, "module_scores")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(module_dir, recursive = TRUE, showWarnings = FALSE)

message("Root: ", normalizePath(root, mustWork = FALSE))
message("Output directory: ", normalizePath(outdir, mustWork = FALSE))
message("Drop missing smoking status from scatter plots: ", drop_missing_smoking)

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

choose_col <- function(dt, candidates = character(), regex = NULL, numeric_only = FALSE) {
  nms <- names(dt)
  for (x in candidates) {
    if (x %in% nms) return(x)
  }
  if (!is.null(regex)) {
    hits <- grep(regex, nms, ignore.case = TRUE, value = TRUE)
    if (numeric_only && length(hits) > 0) {
      hits <- hits[vapply(dt[, ..hits], is.numeric, logical(1))]
    }
    if (length(hits) > 0) return(hits[[1]])
  }
  NA_character_
}

format_p <- function(p) {
  if (!is.finite(p)) return("P = NA")
  if (p < 1e-4) return("P < 1e-4")
  paste0("P = ", formatC(p, format = "fg", digits = 3))
}

format_num <- function(x, digits = 3) {
  if (!is.finite(x)) return("NA")
  formatC(x, format = "fg", digits = digits)
}

format_signed <- function(x, digits = 3) {
  if (!is.finite(x)) return("NA")
  paste0(ifelse(x >= 0, "+", ""), formatC(x, format = "fg", digits = digits))
}

missing_like <- function(x) {
  z <- tolower(trimws(as.character(x)))
  is.na(x) | z %in% c("", "na", "n/a", "nan", "null", "none", "unknown", "unk", "missing")
}

normalize_group_value <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(z))
  out[grepl("low", z)] <- "low"
  out[grepl("high", z)] <- "high"
  out
}

nice_pathway <- function(x) {
  x <- as.character(x)
  x <- sub("^HALLMARK_", "", x, ignore.case = TRUE)
  x <- sub("^KEGG_", "KEGG ", x, ignore.case = TRUE)
  x <- sub("^REACTOME_", "Reactome ", x, ignore.case = TRUE)
  x <- gsub("_", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(tools::toTitleCase(tolower(x)))
}

read_table_auto <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  data.table::fread(path, sep = "\t", data.table = TRUE)
}

standardize_gsea <- function(path) {
  dt <- read_table_auto(path)
  pathway_col <- choose_col(dt, c("pathway", "pathway_name", "term", "gs_name", "NAME"), "pathway|term|gene.*set|gs")
  nes_col <- choose_col(dt, c("NES", "nes"), "^NES$|normalized.*enrichment")
  padj_col <- choose_col(dt, c("padj", "p.adjust", "qval", "FDR", "fdr"), "padj|qval|fdr|p.adjust")
  pval_col <- choose_col(dt, c("pval", "p.value", "pvalue", "P.value"), "^pval$|p.value|pvalue")
  size_col <- choose_col(dt, c("size", "setSize"), "size|set")

  missing <- c(
    if (is.na(pathway_col)) "pathway",
    if (is.na(nes_col)) "NES",
    if (is.na(padj_col) && is.na(pval_col)) "padj_or_pval"
  )
  if (length(missing) > 0) {
    stop("Could not detect required GSEA columns in ", path, ": ", paste(missing, collapse = ", "))
  }

  out <- data.table(
    analysis = sub("\\.GSEA_fgsea\\.tsv$", "", basename(path)),
    pathway = as.character(dt[[pathway_col]]),
    NES = as.numeric(dt[[nes_col]]),
    padj = if (!is.na(padj_col)) as.numeric(dt[[padj_col]]) else NA_real_,
    pval = if (!is.na(pval_col)) as.numeric(dt[[pval_col]]) else NA_real_,
    size = if (!is.na(size_col)) as.numeric(dt[[size_col]]) else NA_real_
  )
  out[, padj_for_plot := fifelse(is.finite(padj), padj, pval)]
  out[, padj_for_plot := pmax(padj_for_plot, .Machine$double.xmin, na.rm = TRUE)]
  out[, neglog10 := -log10(padj_for_plot)]
  out[, pathway_clean := nice_pathway(pathway)]
  out[, direction := fifelse(NES >= 0, "Positive NES", "Negative NES")]
  out[, collection := fifelse(grepl("^HALLMARK_", pathway, ignore.case = TRUE), "Hallmark", "Other")]
  out[grepl(custom_regex, pathway, ignore.case = TRUE), collection := "Custom/key"]
  out[is.finite(NES) & is.finite(padj_for_plot)]
}

plot_gsea_dot <- function(dt, collection_label, output_prefix, n = 20) {
  d <- copy(dt)
  d <- d[collection == collection_label]
  if (nrow(d) == 0) {
    message("No ", collection_label, " GSEA terms found for: ", output_prefix)
    return(invisible(FALSE))
  }

  # Select the top terms by adjusted P value, then display them ordered by NES.
  d <- d[order(padj_for_plot, -abs(NES))]
  d <- d[seq_len(min(n, nrow(d)))]
  d <- d[order(NES)]
  d[, pathway_plot := factor(pathway_clean, levels = unique(pathway_clean))]

  p <- ggplot(d, aes(x = NES, y = pathway_plot)) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey50") +
    geom_point(aes(size = neglog10, colour = NES), alpha = 0.92) +
    scale_colour_gradient2(
      low = "#2166AC", mid = "grey90", high = "#B2182B", midpoint = 0,
      name = "NES"
    ) +
    scale_size_continuous(name = expression(-log[10](adjusted~P)), range = c(2.5, 7.5)) +
    labs(
      title = paste0(collection_label, " GSEA"),
      subtitle = paste0(unique(d$analysis), "; terms ordered by NES"),
      x = "Normalized enrichment score (NES)",
      y = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 10),
      legend.position = "right"
    )

  pdf_file <- paste0(output_prefix, ".", safe_name(collection_label), ".GSEA_dotplot.pdf")
  ggsave(pdf_file, p, width = 8.5, height = max(4.5, 0.32 * nrow(d) + 1.8), limitsize = FALSE)

  if (make_png) {
    png_file <- sub("\\.pdf$", ".png", pdf_file)
    ggsave(png_file, p, width = 8.5, height = max(4.5, 0.32 * nrow(d) + 1.8), dpi = 320, limitsize = FALSE)
  }

  data.table::fwrite(d, sub("\\.pdf$", ".plotted_terms.tsv", pdf_file), sep = "\t")
  invisible(TRUE)
}

make_gsea_plots <- function() {
  gsea_files <- Sys.glob(file.path(root, "GSEA", "*.GSEA_fgsea.tsv"))
  if (length(gsea_files) == 0) {
    warning("No GSEA fgsea files found under: ", file.path(root, "GSEA"))
    return(invisible(NULL))
  }

  all_gsea <- rbindlist(lapply(gsea_files, standardize_gsea), use.names = TRUE, fill = TRUE)
  fwrite(all_gsea, file.path(plot_dir, "all_GSEA_results_for_dotplots.tsv"), sep = "\t")

  for (analysis_name in unique(all_gsea$analysis)) {
    d <- all_gsea[analysis == analysis_name]
    prefix <- file.path(plot_dir, safe_name(analysis_name))
    plot_gsea_dot(d, "Hallmark", prefix, top_n)
    plot_gsea_dot(d, "Custom/key", prefix, top_n)
  }

  for (collection_label in c("Hallmark", "Custom/key")) {
    d <- all_gsea[collection == collection_label]
    if (nrow(d) == 0) next

    # Select top terms within each analysis, then order by NES within each facet.
    d <- d[order(analysis, padj_for_plot, -abs(NES))]
    d <- d[, head(.SD, top_n), by = analysis]
    d <- d[order(analysis, NES)]
    d[, pathway_plot_internal := paste(pathway_clean, analysis, sep = "___")]
    d[, pathway_plot := factor(pathway_plot_internal, levels = unique(pathway_plot_internal))]

    p <- ggplot(d, aes(x = NES, y = pathway_plot)) +
      geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey50") +
      geom_point(aes(size = neglog10, colour = NES), alpha = 0.92) +
      facet_wrap(~analysis, scales = "free_y") +
      scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
      scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", midpoint = 0, name = "NES") +
      scale_size_continuous(name = expression(-log[10](adjusted~P)), range = c(2.2, 6.8)) +
      labs(title = paste0(collection_label, " GSEA dot plot"), subtitle = "Terms ordered by NES within each analysis", x = "NES", y = NULL) +
      theme_classic(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 8))

    pdf_file <- file.path(plot_dir, paste0("all_analyses.", safe_name(collection_label), ".GSEA_dotplot.pdf"))
    ggsave(pdf_file, p, width = 12, height = max(5, 0.28 * length(unique(d$pathway_clean)) + 2), limitsize = FALSE)
    if (make_png) {
      ggsave(sub("\\.pdf$", ".png", pdf_file), p, width = 12, height = max(5, 0.28 * length(unique(d$pathway_clean)) + 2), dpi = 320, limitsize = FALSE)
    }
    fwrite(d, sub("\\.pdf$", ".plotted_terms.tsv", pdf_file), sep = "\t")
  }
}

find_module_table <- function() {
  candidates <- c(
    file.path(root, "module_scores", "sample_module_scores.tsv"),
    file.path(root, "final_summary", "sample_module_scores.tsv")
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

get_lm_stats <- function(d, x_col, y_col = "score_value") {
  stats <- list(
    n = nrow(d),
    slope = NA_real_,
    intercept = NA_real_,
    r2 = NA_real_,
    p = NA_real_
  )
  if (nrow(d) < 3 || length(unique(d[[x_col]])) < 2) return(stats)
  fit <- tryCatch(lm(d[[y_col]] ~ d[[x_col]]), error = function(e) NULL)
  if (is.null(fit)) return(stats)
  sm <- summary(fit)
  coef_tab <- sm$coefficients
  stats$slope <- unname(coef(fit)[2])
  stats$intercept <- unname(coef(fit)[1])
  stats$r2 <- sm$r.squared
  stats$p <- if (nrow(coef_tab) >= 2) coef_tab[2, "Pr(>|t|)"] else NA_real_
  stats
}

plot_module_scatter <- function(d, x_col, x_label, pdf_file, analysis_label) {
  dd <- copy(d)
  dd[, x_plot := as.numeric(get(x_col))]
  dd <- dd[is.finite(x_plot) & is.finite(score_value)]
  if (nrow(dd) < 3) {
    warning("Not enough complete samples for scatter plot: ", pdf_file)
    return(NULL)
  }

  lm_stats <- get_lm_stats(dd, "x_plot", "score_value")
  cor_res <- tryCatch(cor.test(dd$x_plot, dd$score_value, method = "spearman", exact = FALSE), error = function(e) NULL)
  rho <- if (is.null(cor_res)) NA_real_ else unname(cor_res$estimate)
  sp_p <- if (is.null(cor_res)) NA_real_ else cor_res$p.value

  label_text <- paste0(
    "Linear model: R2 = ", sprintf("%.2f", lm_stats$r2), ", ", format_p(lm_stats$p),
    "\nSlope = ", format_signed(lm_stats$slope)
  )
  if (show_spearman) {
    label_text <- paste0(label_text, "\nSpearman rho = ", sprintf("%.2f", rho), ", ", format_p(sp_p))
  }

  label_x <- quantile(dd$x_plot, 0.48, na.rm = TRUE)
  label_y <- quantile(dd$score_value, 0.88, na.rm = TRUE)

  p <- ggplot(dd, aes(x = x_plot, y = score_value)) +
    geom_point(aes(fill = smoking_value), shape = 21, colour = "grey20", size = 2.7, alpha = 0.88) +
    geom_smooth(aes(group = 1), method = "lm", se = FALSE, colour = "black", linewidth = 0.7) +
    annotate("label", x = label_x, y = label_y, label = label_text,
             size = 3.6, label.size = 0.25, fill = "white", hjust = 0.5) +
    labs(
      x = x_label,
      y = "AHR/CYP xenobiotic module score",
      fill = "Smoking",
      title = "AHR/CYP xenobiotic module score versus NCP/CPG",
      subtitle = analysis_label
    ) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "right")

  ggsave(pdf_file, p, width = 6.5, height = 5.3, limitsize = FALSE)
  if (make_png) ggsave(sub("\\.pdf$", ".png", pdf_file), p, width = 6.5, height = 5.3, dpi = 320, limitsize = FALSE)

  data.table(
    analysis = analysis_label,
    x_variable = x_col,
    n = lm_stats$n,
    lm_intercept = lm_stats$intercept,
    lm_slope = lm_stats$slope,
    lm_r2 = lm_stats$r2,
    lm_p = lm_stats$p,
    spearman_rho = rho,
    spearman_p = sp_p
  )
}

make_module_plots <- function() {
  module_file <- find_module_table()
  if (is.na(module_file)) {
    warning("No sample_module_scores.tsv found under module_scores/ or final_summary/.")
    return(invisible(NULL))
  }

  dt <- fread(module_file)
  score_col <- if (nzchar(score_col_arg)) score_col_arg else choose_col(
    dt,
    candidates = c(
      "AHR_CYP_xenobiotic_module_score", "AHR_CYP_module_score",
      "AHR_CYP_score", "AHR_CYP", "xenobiotic_module_score"
    ),
    regex = "AHR.*CYP|CYP.*AHR|xenobiotic",
    numeric_only = TRUE
  )
  if (is.na(score_col) || !(score_col %in% names(dt))) {
    stop("Could not identify module score column. Use --score-col. Available columns: ", paste(names(dt), collapse = ", "))
  }

  group_col <- if (nzchar(group_col_arg)) group_col_arg else choose_col(
    dt,
    candidates = c(
      "CPG_group", "NCP_CPG_group", "NCP.CPG.group", "NCP_group",
      "tumor_NCP_group", "tumors_NCP_group", "NCP_CPG_high_low", "high_low"
    ),
    regex = "CPG.*group|NCP.*group|group"
  )
  if (is.na(group_col) || !(group_col %in% names(dt))) {
    for (nm in names(dt)) {
      vals <- normalize_group_value(dt[[nm]])
      if (all(c("low", "high") %in% vals)) {
        group_col <- nm
        break
      }
    }
  }

  cpg_col <- if (nzchar(cpg_col_arg)) cpg_col_arg else choose_col(
    dt,
    candidates = c("NCP_CPG", "NCP.CPG", "NCP_CPG_value", "NCP_CPG_ratio", "CPG", "NCP", "CPG_value"),
    regex = "NCP.*CPG|CPG.*NCP|NCP|CPG",
    numeric_only = TRUE
  )
  smoking_col <- if (nzchar(smoking_col_arg)) smoking_col_arg else choose_col(
    dt,
    candidates = c("Smoking", "smoking", "smoking_status", "tobacco_status"),
    regex = "smok|tobacco"
  )

  dt[, score_value := as.numeric(get(score_col))]

  # Box plot: high-versus-low contrast.
  if (!is.na(group_col) && group_col %in% names(dt)) {
    d <- copy(dt)
    d[, group_value := normalize_group_value(get(group_col))]
    d <- d[group_value %in% c("low", "high") & is.finite(score_value)]
    d[, group_value := factor(group_value, levels = c("low", "high"))]

    if (nrow(d) > 0 && length(unique(d$group_value)) == 2) {
      wt <- tryCatch(wilcox.test(score_value ~ group_value, data = d, exact = FALSE), error = function(e) NULL)
      pval <- if (is.null(wt)) NA_real_ else wt$p.value

      lm_group <- tryCatch(lm(score_value ~ group_value, data = d), error = function(e) NULL)
      lm_r2 <- if (is.null(lm_group)) NA_real_ else summary(lm_group)$r.squared
      lm_p <- if (is.null(lm_group)) NA_real_ else summary(lm_group)$coefficients["group_valuehigh", "Pr(>|t|)"]
      mean_diff <- if (is.null(lm_group)) NA_real_ else unname(coef(lm_group)["group_valuehigh"])

      stats_dt <- d[, .(
        n = .N,
        median_score = median(score_value, na.rm = TRUE),
        mean_score = mean(score_value, na.rm = TRUE),
        sd_score = sd(score_value, na.rm = TRUE)
      ), by = group_value]
      low_median <- stats_dt[group_value == "low", median_score]
      high_median <- stats_dt[group_value == "high", median_score]
      median_diff <- high_median - low_median

      contrast_dt <- data.table(
        contrast = "high_vs_low",
        score_column = score_col,
        group_column = group_col,
        n_low = stats_dt[group_value == "low", n],
        n_high = stats_dt[group_value == "high", n],
        median_low = low_median,
        median_high = high_median,
        median_difference_high_minus_low = median_diff,
        mean_difference_high_minus_low = mean_diff,
        wilcoxon_p = pval,
        lm_p = lm_p,
        lm_r2 = lm_r2
      )

      y_mid <- mean(range(d$score_value, na.rm = TRUE))
      label_text <- paste0(
        "Contrast: high vs low",
        "\nMedian diff = ", format_signed(median_diff),
        "\nWilcoxon ", format_p(pval),
        "\nLM R2 = ", sprintf("%.2f", lm_r2)
      )

      p <- ggplot(d, aes(x = group_value, y = score_value, fill = group_value)) +
        geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.78, colour = "grey20") +
        geom_jitter(width = 0.12, size = 2.2, alpha = 0.85, colour = "black") +
        annotate("label", x = 1.5, y = y_mid, label = label_text,
                 size = 3.8, label.size = 0.25, fill = "white") +
        scale_fill_manual(values = c("low" = "#F8766D", "high" = "#00BFC4"), guide = "none") +
        labs(
          x = "Tumor NCP/CPG group",
          y = "AHR/CYP xenobiotic module score",
          title = "AHR/CYP xenobiotic module score by tumor NCP/CPG group"
        ) +
        theme_classic(base_size = 13) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5))

      pdf_file <- file.path(module_dir, "tumors_AHR_CYP_module_by_CPG_group.contrast_with_pvalue_R2.pdf")
      ggsave(pdf_file, p, width = 5.8, height = 5.2, limitsize = FALSE)
      if (make_png) ggsave(sub("\\.pdf$", ".png", pdf_file), p, width = 5.8, height = 5.2, dpi = 320, limitsize = FALSE)

      stats_dt[, wilcoxon_p := pval]
      stats_dt[, lm_p := lm_p]
      stats_dt[, lm_r2 := lm_r2]
      fwrite(stats_dt, file.path(module_dir, "tumors_AHR_CYP_module_by_CPG_group.stats.tsv"), sep = "\t")
      fwrite(contrast_dt, file.path(module_dir, "tumors_AHR_CYP_module_by_CPG_group.contrast.tsv"), sep = "\t")
    } else {
      warning("Could not make low/high box plot: group column did not contain both low and high values.")
    }
  } else {
    warning("Could not identify low/high group column. Use --group-col.")
  }

  # Scatter plots: module score versus continuous NCP/CPG value.
  if (!is.na(cpg_col) && cpg_col %in% names(dt)) {
    d <- copy(dt)
    d[, cpg_value := as.numeric(get(cpg_col))]
    d <- d[is.finite(cpg_value) & is.finite(score_value)]

    if (!is.na(smoking_col) && smoking_col %in% names(dt)) {
      d[, smoking_value := as.character(get(smoking_col))]
      d[missing_like(smoking_value), smoking_value := NA_character_]
      if (drop_missing_smoking) {
        removed <- sum(is.na(d$smoking_value))
        if (removed > 0) message("Removing ", removed, " samples with missing smoking status from scatter plots.")
        d <- d[!is.na(smoking_value)]
      } else {
        d[is.na(smoking_value), smoking_value := "Unknown"]
      }
    } else {
      d[, smoking_value := "All samples"]
    }

    if (nrow(d) >= 3) {
      d[, smoking_value := factor(smoking_value)]
      stats_list <- list()

      pdf_file <- file.path(module_dir, "tumors_AHR_CYP_module_vs_CPG.clean_overall_fit.R2_noNA.pdf")
      stats_list[[length(stats_list) + 1L]] <- plot_module_scatter(
        d,
        x_col = "cpg_value",
        x_label = "NCP/CPG value",
        pdf_file = pdf_file,
        analysis_label = "Overall linear fit; missing smoking status excluded"
      )

      d_log <- d[cpg_value > -1]
      d_log[, log1p_cpg_value := log1p(cpg_value)]
      pdf_file2 <- file.path(module_dir, "tumors_AHR_CYP_module_vs_CPG.clean_overall_fit.log1p_x.R2_noNA.pdf")
      stats_list[[length(stats_list) + 1L]] <- plot_module_scatter(
        d_log,
        x_col = "log1p_cpg_value",
        x_label = "log1p(NCP/CPG value)",
        pdf_file = pdf_file2,
        analysis_label = "Overall linear fit on log1p scale; missing smoking status excluded"
      )

      lm_stats_dt <- rbindlist(Filter(Negate(is.null), stats_list), use.names = TRUE, fill = TRUE)
      fwrite(lm_stats_dt, file.path(module_dir, "tumors_AHR_CYP_module_vs_CPG.linear_model_R2.tsv"), sep = "\t")
    } else {
      warning("Not enough complete samples for NCP/CPG scatter plots after filtering missing values.")
    }
  } else {
    warning("Could not identify continuous NCP/CPG column. Use --cpg-col.")
  }

  invisible(TRUE)
}

make_gsea_plots()
make_module_plots()

message("Done. Plots written to: ", normalizePath(outdir, mustWork = FALSE))
