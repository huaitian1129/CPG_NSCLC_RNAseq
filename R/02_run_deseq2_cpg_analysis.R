#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Package 'data.table' is required.")
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("Package 'DESeq2' is required. Install with BiocManager::install('DESeq2').")
  }
  library(data.table)
  library(DESeq2)
})

parse_args <- function(x) {
  args <- list(
    project_dir = ".",
    prep_dir = "results/rnaseq_cpg_deseq2/00_prepared",
    outdir = "results/rnaseq_cpg_deseq2",
    counts_rds = "auto",
    meta_rds = "auto",
    sample_col = "GENEID",
    min_count = "10",
    min_samples = "3",
    min_group_n = "3",
    lfc_shrink = "FALSE",
    run_gsea = "TRUE",
    make_plots = "TRUE",
    seed = "2026"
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

truthy <- function(x) tolower(as.character(x)) %in% c("1", "true", "t", "yes", "y")
message2 <- function(...) message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", ...)

as_clean_factor <- function(x, levels = NULL) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "N/A", "na", "n/a", "NULL", "null")] <- NA_character_
  if (!is.null(levels)) factor(x, levels = levels) else factor(make.names(x))
}

safe_numeric <- function(x) {
  x <- as.character(x)
  x[x %in% c("", "NA", "N/A", "na", "n/a", "NULL", "null")] <- NA_character_
  suppressWarnings(as.numeric(x))
}

get_formula_vars <- function(formula_str) {
  all.vars(as.formula(formula_str))
}

is_full_rank <- function(formula_str, coldata) {
  vars <- get_formula_vars(formula_str)
  if (!all(vars %in% names(coldata))) return(FALSE)
  mm <- tryCatch(model.matrix(as.formula(formula_str), data = coldata), error = function(e) NULL)
  if (is.null(mm)) return(FALSE)
  qr(mm)$rank == ncol(mm)
}

has_min_group_n <- function(x, min_n) {
  tab <- table(droplevels(as.factor(x)))
  length(tab) >= 2 && all(tab >= min_n)
}

clean_deseq_result <- function(res, analysis_name, contrast_label, design_formula, n_samples, n_genes) {
  dt <- as.data.table(as.data.frame(res), keep.rownames = "Gene_Symbol")
  dt[, analysis := analysis_name]
  dt[, contrast := contrast_label]
  dt[, design := design_formula]
  dt[, n_samples := n_samples]
  dt[, n_genes_tested := n_genes]
  setcolorder(dt, c("analysis", "contrast", "Gene_Symbol", setdiff(names(dt), c("analysis", "contrast", "Gene_Symbol"))))
  setorder(dt, padj, pvalue)
  dt
}

write_skip <- function(summary_list, analysis, reason) {
  message2("SKIP ", analysis, ": ", reason)
  data.table(
    analysis = analysis,
    status = "SKIPPED",
    reason = reason,
    design = NA_character_,
    n_samples = NA_integer_,
    n_genes = NA_integer_,
    result_file = NA_character_,
    gsea_file = NA_character_
  )
}

prepare_coldata_for_design <- function(meta, sample_ids, formula_str, response_cols = character()) {
  vars <- unique(c(get_formula_vars(formula_str), response_cols))
  cd <- as.data.frame(meta[match(sample_ids, meta$sample_id_internal)])
  rownames(cd) <- cd$sample_id_internal
  vars <- vars[vars %in% names(cd)]
  if (length(vars) > 0) {
    keep <- stats::complete.cases(cd[, vars, drop = FALSE])
    cd <- cd[keep, , drop = FALSE]
  }
  cd
}

choose_design <- function(meta, sample_ids, candidates, response_cols = character(), min_n = 3, group_col = NULL) {
  for (formula_str in candidates) {
    cd <- prepare_coldata_for_design(meta, sample_ids, formula_str, response_cols)
    if (nrow(cd) < 2) next
    if (!is.null(group_col)) {
      if (!(group_col %in% names(cd))) next
      if (!has_min_group_n(cd[[group_col]], min_n)) next
    }
    if (!is_full_rank(formula_str, cd)) next
    return(list(formula = formula_str, coldata = cd))
  }
  NULL
}

run_deseq_group <- function(counts, meta, sample_ids, analysis_name, group_col, level_a, level_b,
                            design_candidates, outdir, min_group_n = 3) {
  sample_ids <- intersect(sample_ids, colnames(counts))
  if (length(sample_ids) < 2 * min_group_n) {
    return(write_skip(NULL, analysis_name, paste0("Too few candidate samples: ", length(sample_ids))))
  }

  des <- choose_design(
    meta = meta,
    sample_ids = sample_ids,
    candidates = design_candidates,
    response_cols = group_col,
    min_n = min_group_n,
    group_col = group_col
  )
  if (is.null(des)) {
    return(write_skip(NULL, analysis_name, "No valid full-rank design with minimum group sizes."))
  }

  cd <- des$coldata
  cd[[group_col]] <- droplevels(factor(cd[[group_col]]))
  cd[[group_col]] <- relevel(cd[[group_col]], ref = level_b)

  if (!(level_a %in% levels(cd[[group_col]])) || !(level_b %in% levels(cd[[group_col]]))) {
    return(write_skip(NULL, analysis_name, "Requested contrast levels are not both present after filtering."))
  }

  count_sub <- counts[, rownames(cd), drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = count_sub, colData = cd, design = as.formula(des$formula))
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c(group_col, level_a, level_b))

  dt <- clean_deseq_result(
    res = res,
    analysis_name = analysis_name,
    contrast_label = paste0(level_a, "_vs_", level_b),
    design_formula = des$formula,
    n_samples = nrow(cd),
    n_genes = nrow(count_sub)
  )

  result_file <- file.path(outdir, paste0(analysis_name, ".DESeq2_results.tsv"))
  fwrite(dt, result_file, sep = "\t")

  data.table(
    analysis = analysis_name,
    status = "OK",
    reason = "",
    design = des$formula,
    n_samples = nrow(cd),
    n_genes = nrow(count_sub),
    result_file = result_file,
    gsea_file = NA_character_
  )
}

run_deseq_continuous <- function(counts, meta, sample_ids, analysis_name, numeric_col, coefficient_name,
                                 design_candidates, outdir, min_n = 10) {
  sample_ids <- intersect(sample_ids, colnames(counts))
  if (length(sample_ids) < min_n) {
    return(write_skip(NULL, analysis_name, paste0("Too few candidate samples: ", length(sample_ids))))
  }

  des <- choose_design(
    meta = meta,
    sample_ids = sample_ids,
    candidates = design_candidates,
    response_cols = numeric_col,
    min_n = 2,
    group_col = NULL
  )
  if (is.null(des)) {
    return(write_skip(NULL, analysis_name, "No valid full-rank design."))
  }

  cd <- des$coldata
  if (length(unique(cd[[numeric_col]])) < 3) {
    return(write_skip(NULL, analysis_name, "Continuous variable has fewer than 3 unique values."))
  }

  count_sub <- counts[, rownames(cd), drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = count_sub, colData = cd, design = as.formula(des$formula))
  dds <- DESeq(dds, quiet = TRUE)

  rn <- resultsNames(dds)
  coef_hit <- rn[rn == coefficient_name]
  if (length(coef_hit) == 0) {
    coef_hit <- grep(coefficient_name, rn, value = TRUE, fixed = TRUE)
  }
  if (length(coef_hit) == 0) {
    return(write_skip(NULL, analysis_name, paste0("Coefficient not found. Available: ", paste(rn, collapse = ", "))))
  }

  res <- results(dds, name = coef_hit[[1]])
  dt <- clean_deseq_result(
    res = res,
    analysis_name = analysis_name,
    contrast_label = coef_hit[[1]],
    design_formula = des$formula,
    n_samples = nrow(cd),
    n_genes = nrow(count_sub)
  )

  result_file <- file.path(outdir, paste0(analysis_name, ".DESeq2_results.tsv"))
  fwrite(dt, result_file, sep = "\t")

  data.table(
    analysis = analysis_name,
    status = "OK",
    reason = "",
    design = des$formula,
    n_samples = nrow(cd),
    n_genes = nrow(count_sub),
    result_file = result_file,
    gsea_file = NA_character_
  )
}

make_gene_sets <- function() {
  # Built-in targeted pathways. These are always available and are sufficient for
  # the NCP/CPG, tobacco-response, AhR/CYP, NRF2, xenobiotic, and inflammation questions.
  custom <- list(
    AHR_CYP_XENOBIOTIC_CORE = c("AHR", "AHRR", "ARNT", "CYP1A1", "CYP1B1", "CYP1A2", "NQO1", "ALDH3A1", "UGT1A6", "UGT1A7", "UGT1A9", "TIPARP"),
    CYP1A1_CYP1B1_AHR_AXIS = c("CYP1A1", "CYP1B1", "AHR", "AHRR", "ARNT", "TIPARP", "NQO1", "ALDH3A1"),
    XENOBIOTIC_PHASE_I_II = c("CYP1A1", "CYP1B1", "CYP2A6", "CYP2E1", "CYP3A4", "CYP3A5", "EPHX1", "NQO1", "NQO2", "GSTA1", "GSTA2", "GSTM1", "GSTM2", "GSTM3", "GSTP1", "UGT1A1", "UGT1A6", "UGT1A9", "SULT1A1", "ALDH3A1"),
    NRF2_OXIDATIVE_STRESS = c("NFE2L2", "KEAP1", "NQO1", "HMOX1", "GCLC", "GCLM", "GSR", "GSS", "TXNRD1", "PRDX1", "PRDX6", "SOD1", "SOD2", "CAT", "GPX2", "SRXN1", "SQSTM1", "FTH1", "FTL"),
    INFLAMMATION_NFKB_CYTOKINE = c("NFKB1", "NFKB2", "RELA", "RELB", "REL", "TNF", "IL1B", "IL6", "CXCL8", "CXCL1", "CXCL2", "CXCL3", "CCL2", "CCL3", "CCL4", "PTGS2", "ICAM1", "JUN", "FOS"),
    TOBACCO_SMOKE_METABOLISM = c("CYP1A1", "CYP1B1", "AHRR", "AHR", "NQO1", "ALDH3A1", "GSTM1", "GSTP1", "GSTA1", "UGT1A6", "AKR1C1", "AKR1C2", "AKR1C3", "EPHX1"),
    DNA_DAMAGE_STRESS = c("TP53", "CDKN1A", "GADD45A", "DDB2", "XPC", "ERCC1", "ERCC2", "MDM2", "ATM", "ATR", "CHEK1", "CHEK2"),
    EPITHELIAL_STRESS_KERATIN = c("KRT5", "KRT14", "KRT6A", "KRT6B", "KRT16", "KRT17", "S100A8", "S100A9", "SPRR1B", "SPRR2A", "PI3", "LCN2")
  )

  custom <- lapply(custom, function(x) sort(unique(as.character(x))))
  custom <- custom[lengths(custom) > 0]

  # Optional MSigDB hallmark addition. If msigdbr/msigdbdf are unavailable or the
  # local msigdbr version has changed, keep the built-in custom sets and continue.
  if (requireNamespace("msigdbr", quietly = TRUE)) {
    msig <- tryCatch({
      tryCatch(
        msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
        error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H")
      )
    }, error = function(e) {
      warning("Optional msigdbr Hallmark gene sets not loaded: ", conditionMessage(e))
      NULL
    })

    if (!is.null(msig) && all(c("gs_name", "gene_symbol") %in% names(msig))) {
      h <- split(as.character(msig$gene_symbol), as.character(msig$gs_name))
      h <- lapply(h, function(x) sort(unique(x[nzchar(x)])))
      keep <- grep("XENOBIOTIC|OXIDATIVE|INFLAMMATORY|TNFA|IL6|HYPOXIA|P53|APOPTOSIS|EPITHELIAL", names(h), ignore.case = TRUE, value = TRUE)
      if (length(keep) > 0) custom <- c(custom, h[keep])
    }
  }

  # Do not call unique() on the list itself: that can drop names in some R versions.
  custom <- custom[!duplicated(names(custom))]
  stopifnot(length(custom) > 0, !is.null(names(custom)), all(nzchar(names(custom))))
  custom
}

run_fgsea_for_result <- function(result_file, gene_sets, outdir) {
  analysis_name <- sub("\\.DESeq2_results\\.tsv$", "", basename(result_file))
  dt <- fread(result_file)
  if (!all(c("Gene_Symbol", "stat") %in% names(dt))) {
    return(NA_character_)
  }
  ranks <- dt[!is.na(stat) & !is.na(Gene_Symbol), .(Gene_Symbol, stat)]
  ranks <- ranks[!duplicated(Gene_Symbol)]
  stats <- ranks$stat
  names(stats) <- ranks$Gene_Symbol
  stats <- sort(stats, decreasing = TRUE)

  ranked_file <- file.path(outdir, paste0(analysis_name, ".ranked_genes.tsv"))
  fwrite(data.table(Gene_Symbol = names(stats), rank_stat = as.numeric(stats)), ranked_file, sep = "\t")

  if (length(gene_sets) == 0 || is.null(names(gene_sets)) || any(!nzchar(names(gene_sets)))) {
    warning("No named gene sets available; wrote ranked gene list only for ", analysis_name)
    return(NA_character_)
  }

  if (!requireNamespace("fgsea", quietly = TRUE)) {
    warning("Package fgsea not installed; wrote ranked gene list only for ", analysis_name)
    return(NA_character_)
  }

  # Seeded per analysis so fgsea permutation P values are reproducible.
  set.seed(as.integer(args$seed))
  fg <- tryCatch({
    fgsea::fgsea(pathways = gene_sets, stats = stats, minSize = 5, maxSize = 500, eps = 0)
  }, error = function(e) {
    warning("fgsea failed for ", analysis_name, ": ", conditionMessage(e))
    NULL
  })
  if (is.null(fg)) return(NA_character_)

  fg <- as.data.table(fg)
  if (nrow(fg) == 0) {
    fg <- data.table(pathway = character(), pval = numeric(), padj = numeric(), ES = numeric(), NES = numeric(), size = integer(), leadingEdge = character())
  }
  if ("leadingEdge" %in% names(fg) && is.list(fg$leadingEdge)) {
    fg[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))]
  }
  if (all(c("padj", "NES") %in% names(fg)) && nrow(fg) > 0) {
    fg[, absNES_for_order := abs(NES)]
    setorder(fg, padj, -absNES_for_order)
    fg[, absNES_for_order := NULL]
  }
  gsea_file <- file.path(outdir, paste0(analysis_name, ".GSEA_fgsea.tsv"))
  fwrite(fg, gsea_file, sep = "\t")
  gsea_file
}

make_module_scores <- function(vst_mat, meta, gene_sets, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  rn <- rownames(vst_mat)
  scores <- data.table(sample_id_internal = colnames(vst_mat))

  module_summary <- list()

  for (nm in names(gene_sets)) {
    genes <- unique(gene_sets[[nm]])
    present <- intersect(genes, rn)
    module_summary[[length(module_summary) + 1L]] <- data.table(
      module = nm,
      n_genes_defined = length(genes),
      n_genes_present = length(present),
      present_genes = paste(present, collapse = ";")
    )
    if (length(present) >= 2) {
      z <- t(scale(t(vst_mat[present, , drop = FALSE])))
      z[is.na(z)] <- 0
      scores[, (nm) := colMeans(z, na.rm = TRUE)]
    } else {
      scores[, (nm) := NA_real_]
    }
  }

  module_cov <- rbindlist(module_summary, use.names = TRUE, fill = TRUE)
  if (nrow(module_cov) == 0) {
    module_cov <- data.table(module = character(), n_genes_defined = integer(), n_genes_present = integer(), present_genes = character())
  }
  fwrite(module_cov, file.path(outdir, "module_gene_coverage.tsv"), sep = "\t")

  meta2 <- copy(meta)
  score_dt <- merge(meta2, scores, by = "sample_id_internal", all.x = TRUE, sort = FALSE)
  fwrite(score_dt, file.path(outdir, "sample_module_scores.tsv"), sep = "\t")

  module_names <- names(gene_sets)
  module_names <- module_names[module_names %in% names(score_dt)]

  cor_list <- list()
  for (module in module_names) {
    dt <- score_dt[tissue_type == "Tumor" & !is.na(CPG_value) & !is.na(get(module))]
    if (nrow(dt) >= 5 && length(unique(dt$CPG_value)) >= 3) {
      ct <- suppressWarnings(cor.test(dt[[module]], dt$CPG_value, method = "spearman"))
      cor_list[[length(cor_list) + 1L]] <- data.table(
        module = module,
        n = nrow(dt),
        spearman_rho = unname(ct$estimate),
        pvalue = ct$p.value
      )
    } else {
      cor_list[[length(cor_list) + 1L]] <- data.table(
        module = module,
        n = nrow(dt),
        spearman_rho = NA_real_,
        pvalue = NA_real_
      )
    }
  }
  cor_dt <- rbindlist(cor_list, use.names = TRUE, fill = TRUE)
  if (nrow(cor_dt) == 0 || !("pvalue" %in% names(cor_dt))) {
    cor_dt <- data.table(module = character(), n = integer(), spearman_rho = numeric(), pvalue = numeric())
  }
  cor_dt[, padj := p.adjust(pvalue, method = "BH")]
  if (nrow(cor_dt) > 0) setorder(cor_dt, pvalue)
  fwrite(cor_dt, file.path(outdir, "module_score_vs_CPG_spearman_tumors.tsv"), sep = "\t")

  lm_list <- list()
  for (module in module_names) {
    dt <- score_dt[tissue_type == "Tumor" & !is.na(CPG_z) & !is.na(get(module))]
    if (nrow(dt) >= 8 && length(unique(dt$CPG_z)) >= 3) {
      # Fallback linear model strategy.
      formulas <- c(
        paste0("`", module, "` ~ CPG_z + smoking_group + Stage_clean"),
        paste0("`", module, "` ~ CPG_z + smoking_group"),
        paste0("`", module, "` ~ CPG_z + Stage_clean"),
        paste0("`", module, "` ~ CPG_z")
      )
      fit_ok <- FALSE
      for (ff in formulas) {
        vars <- all.vars(as.formula(ff))
        dt2 <- as.data.frame(dt[complete.cases(as.data.frame(dt[, ..vars])), ])
        if (nrow(dt2) < 8) next
        mm <- tryCatch(model.matrix(as.formula(ff), dt2), error = function(e) NULL)
        if (is.null(mm) || qr(mm)$rank < ncol(mm)) next
        fit <- tryCatch(lm(as.formula(ff), data = dt2), error = function(e) NULL)
        if (is.null(fit)) next
        co <- coef(summary(fit))
        if ("CPG_z" %in% rownames(co)) {
          lm_list[[length(lm_list) + 1L]] <- data.table(
            module = module,
            n = nrow(dt2),
            formula = ff,
            beta_CPG_z = co["CPG_z", "Estimate"],
            pvalue_CPG_z = co["CPG_z", "Pr(>|t|)"]
          )
          fit_ok <- TRUE
          break
        }
      }
      if (!fit_ok) {
        lm_list[[length(lm_list) + 1L]] <- data.table(module = module, n = nrow(dt), formula = NA_character_, beta_CPG_z = NA_real_, pvalue_CPG_z = NA_real_)
      }
    } else {
      lm_list[[length(lm_list) + 1L]] <- data.table(module = module, n = nrow(dt), formula = NA_character_, beta_CPG_z = NA_real_, pvalue_CPG_z = NA_real_)
    }
  }
  lm_dt <- rbindlist(lm_list, use.names = TRUE, fill = TRUE)
  if (nrow(lm_dt) == 0 || !("pvalue_CPG_z" %in% names(lm_dt))) {
    lm_dt <- data.table(module = character(), n = integer(), formula = character(), beta_CPG_z = numeric(), pvalue_CPG_z = numeric())
  }
  lm_dt[, padj_CPG_z := p.adjust(pvalue_CPG_z, method = "BH")]
  if (nrow(lm_dt) > 0) setorder(lm_dt, pvalue_CPG_z)
  fwrite(lm_dt, file.path(outdir, "module_score_linear_models_tumors.tsv"), sep = "\t")

  # Smoking-like score: average of core AHR/CYP + tobacco metabolism modules if present.
  score_cols <- intersect(c("AHR_CYP_XENOBIOTIC_CORE", "CYP1A1_CYP1B1_AHR_AXIS", "TOBACCO_SMOKE_METABOLISM"), names(score_dt))
  if (length(score_cols) > 0) {
    score_dt[, smoking_like_score := rowMeans(.SD, na.rm = TRUE), .SDcols = score_cols]
    fwrite(score_dt[, c("sample_id_internal", "tissue_type", "CPG_value", "CPG_group", "smoking_group", "smoking_like_score"), with = FALSE],
           file.path(outdir, "smoking_like_signature_scores.tsv"), sep = "\t")

    ns <- score_dt[tissue_type == "Tumor" & smoking_group == "never" & !is.na(smoking_like_score)]
    if (nrow(ns) >= 3 && length(unique(ns$CPG_group)) >= 2) {
      wt <- wilcox.test(smoking_like_score ~ CPG_group, data = ns)
      fwrite(data.table(n = nrow(ns), pvalue = wt$p.value), file.path(outdir, "never_smoker_high_CPG_smoking_like_score_test.tsv"), sep = "\t")
    } else {
      fwrite(data.table(n = nrow(ns), note = "Too few never-smoker tumor samples or no high/low CPG groups."), file.path(outdir, "never_smoker_high_CPG_smoking_like_score_test.tsv"), sep = "\t")
    }
  }

  invisible(score_dt)
}

make_basic_plots <- function(score_dt, outdir) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    warning("ggplot2 not installed; skipping plots.")
    return(invisible(NULL))
  }
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  library(ggplot2)

  if (all(c("CPG_value", "AHR_CYP_XENOBIOTIC_CORE") %in% names(score_dt))) {
    dt <- score_dt[tissue_type == "Tumor" & !is.na(CPG_value) & !is.na(AHR_CYP_XENOBIOTIC_CORE)]
    if (nrow(dt) > 0) {
      p <- ggplot(dt, aes(x = CPG_value, y = AHR_CYP_XENOBIOTIC_CORE, color = smoking_group)) +
        geom_point(size = 2) +
        geom_smooth(method = "lm", se = TRUE) +
        theme_bw(base_size = 11) +
        labs(x = "NCP/CPG value", y = "AHR/CYP xenobiotic module score", color = "Smoking")
      ggsave(file.path(outdir, "tumors_AHR_CYP_module_vs_CPG.pdf"), p, width = 6.5, height = 5)
    }
  }

  if (all(c("CPG_group", "AHR_CYP_XENOBIOTIC_CORE") %in% names(score_dt))) {
    dt <- score_dt[tissue_type == "Tumor" & !is.na(CPG_group) & !is.na(AHR_CYP_XENOBIOTIC_CORE)]
    if (nrow(dt) > 0) {
      p <- ggplot(dt, aes(x = CPG_group, y = AHR_CYP_XENOBIOTIC_CORE, fill = CPG_group)) +
        geom_boxplot(outlier.shape = NA) +
        geom_jitter(width = 0.15, size = 1.8) +
        theme_bw(base_size = 11) +
        labs(x = "Tumor NCP/CPG group", y = "AHR/CYP xenobiotic module score") +
        guides(fill = "none")
      ggsave(file.path(outdir, "tumors_AHR_CYP_module_by_CPG_group.pdf"), p, width = 5.5, height = 5)
    }
  }
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
project_dir <- normalizePath(args$project_dir, mustWork = FALSE)
if (!dir.exists(project_dir)) stop("Project directory does not exist: ", project_dir)

prep_dir <- if (grepl("^/", args$prep_dir)) args$prep_dir else file.path(project_dir, args$prep_dir)
outdir <- if (grepl("^/", args$outdir)) args$outdir else file.path(project_dir, args$outdir)
counts_rds <- if (args$counts_rds == "auto") file.path(prep_dir, "integer_counts_gene_symbol.rds") else args$counts_rds
meta_rds <- if (args$meta_rds == "auto") file.path(prep_dir, "metadata_matched_prepared.rds") else args$meta_rds

if (!file.exists(counts_rds)) stop("Counts RDS not found: ", counts_rds)
if (!file.exists(meta_rds)) stop("Metadata RDS not found: ", meta_rds)

dirs <- list(
  deseq = file.path(outdir, "DESeq2"),
  gsea = file.path(outdir, "GSEA"),
  module = file.path(outdir, "module_scores"),
  plots = file.path(outdir, "plots"),
  qc = file.path(outdir, "QC")
)
lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE)

message2("Loading counts: ", counts_rds)
counts <- readRDS(counts_rds)
message2("Loading metadata: ", meta_rds)
meta <- as.data.table(readRDS(meta_rds))

if (!(args$sample_col %in% names(meta))) stop("Metadata sample column not found: ", args$sample_col)
meta[, sample_id_internal := as.character(get(args$sample_col))]

common <- intersect(colnames(counts), meta$sample_id_internal)
if (length(common) < 2) stop("Fewer than 2 samples overlap between counts and metadata.")
meta <- meta[match(common, sample_id_internal)]
counts <- counts[, common, drop = FALSE]
stopifnot(identical(colnames(counts), meta$sample_id_internal))

min_count <- as.integer(args$min_count)
min_samples <- as.integer(args$min_samples)
min_group_n <- as.integer(args$min_group_n)

keep_genes <- rowSums(counts >= min_count) >= min_samples
counts_f <- counts[keep_genes, , drop = FALSE]

message2("Samples: ", ncol(counts_f))
message2("Genes before filtering: ", nrow(counts))
message2("Genes after filtering: ", nrow(counts_f))

fwrite(data.table(metric = c("n_samples", "n_genes_before_filter", "n_genes_after_filter", "min_count", "min_samples"),
                  value = c(ncol(counts_f), nrow(counts), nrow(counts_f), min_count, min_samples)),
       file.path(dirs$qc, "deseq2_filter_summary.tsv"), sep = "\t")

# Ensure factors have stable levels.
meta[, tissue_type := factor(as.character(tissue_type), levels = c("Normal", "Tumor"))]
meta[, CPG_group := factor(as.character(CPG_group), levels = c("low", "high"))]
meta[, smoking_group := factor(as.character(smoking_group), levels = c("never", "former", "current"))]
meta[, Stage_clean := factor(as.character(Stage_clean))]
meta[, Project_clean := factor(as.character(Project_clean))]
meta[, CPG_z := safe_numeric(CPG_z)]
meta[, CPG_value := safe_numeric(CPG_value)]

# Analysis sample sets.
tumor_samples <- meta[tissue_type == "Tumor" & !is.na(CPG_value), sample_id_internal]
tumor_highlow_samples <- meta[tissue_type == "Tumor" & !is.na(CPG_group), sample_id_internal]
tumor_smoking_samples <- meta[tissue_type == "Tumor" & smoking_group %in% c("never", "current"), sample_id_internal]
never_tumor_samples <- meta[tissue_type == "Tumor" & smoking_group == "never" & !is.na(CPG_group), sample_id_internal]
never_high_tumor_vs_normal_samples <- meta[(smoking_group == "never") & (tissue_type == "Normal" | (tissue_type == "Tumor" & CPG_group == "high")), sample_id_internal]

# Case/control label for never-smoker high-CPG tumor vs normal.
meta[, never_high_CPG_tumor_case := NA_character_]
meta[smoking_group == "never" & tissue_type == "Normal", never_high_CPG_tumor_case := "normal"]
meta[smoking_group == "never" & tissue_type == "Tumor" & CPG_group == "high", never_high_CPG_tumor_case := "high_CPG_tumor"]
meta[, never_high_CPG_tumor_case := factor(never_high_CPG_tumor_case, levels = c("normal", "high_CPG_tumor"))]

# Candidate designs. The script automatically falls back if a design is not full rank or has too many missing values.
designs_group <- c("~ smoking_group + Stage_clean + CPG_group", "~ smoking_group + CPG_group", "~ Stage_clean + CPG_group", "~ CPG_group")
designs_cont <- c("~ smoking_group + Stage_clean + CPG_z", "~ smoking_group + CPG_z", "~ Stage_clean + CPG_z", "~ CPG_z")
designs_smoking <- c("~ Stage_clean + smoking_group", "~ smoking_group")
designs_simple_case <- c("~ never_high_CPG_tumor_case")

summary_list <- list()

summary_list[[length(summary_list) + 1L]] <- run_deseq_group(
  counts = counts_f,
  meta = meta,
  sample_ids = tumor_highlow_samples,
  analysis_name = "tumors_highNCP_vs_lowNCP",
  group_col = "CPG_group",
  level_a = "high",
  level_b = "low",
  design_candidates = designs_group,
  outdir = dirs$deseq,
  min_group_n = min_group_n
)

summary_list[[length(summary_list) + 1L]] <- run_deseq_continuous(
  counts = counts_f,
  meta = meta,
  sample_ids = tumor_samples,
  analysis_name = "tumors_continuous_NCP",
  numeric_col = "CPG_z",
  coefficient_name = "CPG_z",
  design_candidates = designs_cont,
  outdir = dirs$deseq,
  min_n = 10
)

summary_list[[length(summary_list) + 1L]] <- run_deseq_group(
  counts = counts_f,
  meta = meta,
  sample_ids = tumor_smoking_samples,
  analysis_name = "tumors_currentSmoker_vs_neverSmoker",
  group_col = "smoking_group",
  level_a = "current",
  level_b = "never",
  design_candidates = designs_smoking,
  outdir = dirs$deseq,
  min_group_n = min_group_n
)

summary_list[[length(summary_list) + 1L]] <- run_deseq_group(
  counts = counts_f,
  meta = meta,
  sample_ids = never_tumor_samples,
  analysis_name = "neverSmoker_tumors_highNCP_vs_lowNCP",
  group_col = "CPG_group",
  level_a = "high",
  level_b = "low",
  design_candidates = c("~ CPG_group"),
  outdir = dirs$deseq,
  min_group_n = min_group_n
)

summary_list[[length(summary_list) + 1L]] <- run_deseq_group(
  counts = counts_f,
  meta = meta,
  sample_ids = never_high_tumor_vs_normal_samples,
  analysis_name = "neverSmoker_highNCP_tumor_vs_neverSmoker_normal",
  group_col = "never_high_CPG_tumor_case",
  level_a = "high_CPG_tumor",
  level_b = "normal",
  design_candidates = designs_simple_case,
  outdir = dirs$deseq,
  min_group_n = min_group_n
)

summary_dt <- rbindlist(summary_list, use.names = TRUE, fill = TRUE)

# GSEA.
gene_sets <- make_gene_sets()
message2("Gene sets available: ", length(gene_sets))
gs_dt <- rbindlist(
  lapply(names(gene_sets), function(nm) {
    data.table(pathway = nm, gene = unique(as.character(gene_sets[[nm]])))
  }),
  use.names = TRUE,
  fill = TRUE
)
if (nrow(gs_dt) == 0) {
  gs_dt <- data.table(pathway = character(), gene = character())
}
fwrite(gs_dt, file.path(dirs$gsea, "pathway_gene_sets_used.tsv"), sep = "\t")

if (truthy(args$run_gsea)) {
  ok_results <- summary_dt[status == "OK" & !is.na(result_file), result_file]
  for (rf in ok_results) {
    gf <- run_fgsea_for_result(rf, gene_sets, dirs$gsea)
    summary_dt[result_file == rf, gsea_file := gf]
  }
}

fwrite(summary_dt, file.path(dirs$qc, "DESeq2_analysis_summary.tsv"), sep = "\t")

# VST and module scores.
message2("Computing VST and module scores.")
dds_all <- DESeqDataSetFromMatrix(countData = counts_f, colData = as.data.frame(meta), design = ~ 1)
dds_all <- estimateSizeFactors(dds_all)
vsd <- varianceStabilizingTransformation(dds_all, blind = TRUE)
vst_mat <- assay(vsd)
saveRDS(vst_mat, file.path(dirs$qc, "vst_matrix_filtered_genes.rds"))
score_dt <- make_module_scores(vst_mat, meta, gene_sets, dirs$module)

if (truthy(args$make_plots)) {
  make_basic_plots(score_dt, dirs$plots)
}

# Top target gene extraction for quick review.
target_genes <- unique(unlist(gene_sets[intersect(c("AHR_CYP_XENOBIOTIC_CORE", "XENOBIOTIC_PHASE_I_II", "NRF2_OXIDATIVE_STRESS", "INFLAMMATION_NFKB_CYTOKINE"), names(gene_sets))], use.names = FALSE))
target_out <- list()
for (rf in summary_dt[status == "OK" & !is.na(result_file), result_file]) {
  dt <- fread(rf)
  hit <- dt[Gene_Symbol %in% target_genes]
  hit[, source_result := basename(rf)]
  target_out[[length(target_out) + 1L]] <- hit
}
if (length(target_out) > 0) {
  target_dt <- rbindlist(target_out, use.names = TRUE, fill = TRUE)
  fwrite(target_dt, file.path(dirs$deseq, "target_detox_AHR_CYP_NRF2_inflammation_genes.all_results.tsv"), sep = "\t")
}

message2("Done.")
message2("DESeq2 results: ", dirs$deseq)
message2("GSEA results: ", dirs$gsea)
message2("Module scores: ", dirs$module)
message2("QC summary: ", file.path(dirs$qc, "DESeq2_analysis_summary.tsv"))
