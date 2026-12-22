#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Package 'data.table' is required.")
  library(data.table)
})

parse_args <- function(x) {
  args <- list(
    project_dir = ".",
    expr = "auto",
    meta = "auto",
    outdir = "results/rnaseq_cpg_deseq2",
    sample_col = "GENEID",
    tissue_col = "T/NT",
    cpg_col = NULL,
    smoking_col = "SMOKING (0= NSK, 1 = FORMER 2 = CURRENT)",
    stage_col = "Stage",
    project_col = "Project ID",
    gene_id_col = "gene_id",
    gene_symbol_col = "auto",
    round_method = "round",
    write_integer_tsv = "TRUE"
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

first_existing <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

read_any_table <- function(path) {
  if (!file.exists(path)) stop("Input file not found: ", path)
  ext <- tolower(basename(path))
  if (grepl("\\.rds$", ext)) {
    return(readRDS(path))
  }
  if (grepl("\\.tsv$|\\.tsv\\.gz$|\\.txt$|\\.txt\\.gz$", ext)) {
    return(fread(path, sep = "\t", data.table = FALSE))
  }
  if (grepl("\\.csv$|\\.csv\\.gz$", ext)) {
    return(fread(path, data.table = FALSE))
  }
  fread(path, data.table = FALSE)
}

resolve_expr_path <- function(project_dir, expr_arg) {
  if (!identical(expr_arg, "auto")) return(expr_arg)
  candidates <- c(
    file.path(project_dir, "inputs", "rnaseq", "data_gene_symbol_avg.rds"),
    file.path(project_dir, "inputs", "rnaseq", "expected_counts.rds"),
    file.path(project_dir, "inputs", "rnaseq", "rnaseq_expected_counts.rds"),
    file.path(project_dir, "data_gene_symbol_avg.rds"),
    file.path(project_dir, "expected_counts.rds"),
    file.path(project_dir, "rnaseq_expected_counts.rds"),
    file.path(project_dir, "inputs", "rnaseq", "data_gene_symbol_avg.csv"),
    file.path(project_dir, "inputs", "rnaseq", "data_gene_symbol_avg.tsv"),
    file.path(project_dir, "inputs", "rnaseq", "expected_counts.csv"),
    file.path(project_dir, "inputs", "rnaseq", "expected_counts.tsv"),
    file.path(project_dir, "data_gene_symbol_avg.csv"),
    file.path(project_dir, "data_gene_symbol_avg.tsv"),
    file.path(project_dir, "expected_counts.csv"),
    file.path(project_dir, "expected_counts.tsv")
  )
  first_existing(candidates)
}

resolve_meta_path <- function(project_dir, meta_arg) {
  if (!identical(meta_arg, "auto")) return(meta_arg)
  candidates <- c(
    file.path(project_dir, "inputs", "rnaseq", "meta_rnaseq.rds"),
    file.path(project_dir, "inputs", "rnaseq", "metadata.rds"),
    file.path(project_dir, "meta_rnaseq.rds"),
    file.path(project_dir, "metadata.rds"),
    file.path(project_dir, "inputs", "rnaseq", "meta_rnaseq.csv"),
    file.path(project_dir, "inputs", "rnaseq", "meta_rnaseq.tsv"),
    file.path(project_dir, "inputs", "rnaseq", "metadata.csv"),
    file.path(project_dir, "inputs", "rnaseq", "metadata.tsv"),
    file.path(project_dir, "meta_rnaseq.csv"),
    file.path(project_dir, "meta_rnaseq.tsv"),
    file.path(project_dir, "metadata.csv"),
    file.path(project_dir, "metadata.tsv")
  )
  first_existing(candidates)
}

is_default_rownames <- function(x) {
  rn <- rownames(x)
  if (is.null(rn)) return(TRUE)
  identical(rn, as.character(seq_len(nrow(x))))
}

sanitize_symbol <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "N/A", "na", "n/a")] <- NA_character_
  x
}

prepare_expression_dt <- function(expr, args) {
  expr_dt <- as.data.table(expr, keep.rownames = "rowname_tmp")

  # Remove automatic rowname column if it is just 1:n.
  if ("rowname_tmp" %in% names(expr_dt)) {
    if (identical(expr_dt[["rowname_tmp"]], as.character(seq_len(nrow(expr_dt))))) {
      expr_dt[, rowname_tmp := NULL]
    }
  }

  symbol_source <- NA_character_

  if (args$gene_id_col %in% names(expr_dt)) {
    expr_dt[, Gene_Symbol := fifelse(
      grepl("_", as.character(get(args$gene_id_col))),
      sub("^[^_]+_", "", as.character(get(args$gene_id_col))),
      as.character(get(args$gene_id_col))
    )]
    symbol_source <- args$gene_id_col
  } else {
    requested_symbol <- args$gene_symbol_col
    symbol_candidates <- c(
      requested_symbol,
      "Gene_Symbol", "gene_symbol", "gene", "Gene", "SYMBOL", "symbol", "hgnc_symbol",
      "rowname_tmp"
    )
    symbol_candidates <- unique(symbol_candidates[!is.na(symbol_candidates) & symbol_candidates != "auto"])
    hit <- symbol_candidates[symbol_candidates %in% names(expr_dt)]
    if (length(hit) > 0) {
      expr_dt[, Gene_Symbol := as.character(get(hit[[1]]))]
      symbol_source <- hit[[1]]
    } else {
      # Last fallback: first non-numeric column is treated as Gene_Symbol.
      non_numeric <- names(expr_dt)[vapply(expr_dt, function(z) !is.numeric(z) && !is.integer(z), logical(1))]
      if (length(non_numeric) > 0) {
        expr_dt[, Gene_Symbol := as.character(get(non_numeric[[1]]))]
        symbol_source <- non_numeric[[1]]
      } else {
        stop("Could not identify gene symbols. Provide --gene_id_col or --gene_symbol_col.")
      }
    }
  }

  expr_dt[, Gene_Symbol := sanitize_symbol(Gene_Symbol)]
  expr_dt <- expr_dt[!is.na(Gene_Symbol)]

  annotation_cols <- unique(c(
    "Gene_Symbol", args$gene_id_col, args$gene_symbol_col, "gene_symbol", "gene", "Gene",
    "SYMBOL", "symbol", "hgnc_symbol", "rowname_tmp", symbol_source
  ))
  annotation_cols <- annotation_cols[annotation_cols %in% names(expr_dt)]
  sample_cols <- setdiff(names(expr_dt), annotation_cols)

  if (length(sample_cols) == 0) stop("No sample expression columns found.")

  expr_dt[, (sample_cols) := lapply(.SD, function(z) suppressWarnings(as.numeric(z))), .SDcols = sample_cols]

  all_na_cols <- sample_cols[vapply(expr_dt[, ..sample_cols], function(z) all(is.na(z)), logical(1))]
  if (length(all_na_cols) > 0) {
    warning("Removing all-NA expression columns: ", paste(all_na_cols, collapse = ", "))
    sample_cols <- setdiff(sample_cols, all_na_cols)
  }

  message2("Gene symbol source: ", symbol_source)
  message2("Expression rows before collapsing: ", nrow(expr_dt))
  message2("Expression sample columns: ", length(sample_cols))

  # Average expected counts for duplicated symbols.
  collapsed <- expr_dt[, lapply(.SD, mean, na.rm = TRUE), by = Gene_Symbol, .SDcols = sample_cols]
  for (cc in sample_cols) {
    idx <- which(is.nan(collapsed[[cc]]))
    if (length(idx) > 0) set(collapsed, i = idx, j = cc, value = NA_real_)
  }
  setorder(collapsed, Gene_Symbol)

  list(dt = collapsed, sample_cols = sample_cols, symbol_source = symbol_source)
}

prepare_metadata_dt <- function(meta, args) {
  meta_dt <- as.data.table(meta, keep.rownames = "rowname_tmp")

  if (!(args$sample_col %in% names(meta_dt))) {
    if ("rowname_tmp" %in% names(meta_dt)) {
      meta_dt[, (args$sample_col) := as.character(rowname_tmp)]
    } else {
      stop("Sample column not found in metadata: ", args$sample_col)
    }
  }

  meta_dt[, (args$sample_col) := as.character(get(args$sample_col))]
  meta_dt <- meta_dt[!is.na(get(args$sample_col)) & get(args$sample_col) != ""]

  if (anyDuplicated(meta_dt[[args$sample_col]]) > 0) {
    dup <- unique(meta_dt[[args$sample_col]][duplicated(meta_dt[[args$sample_col]])])
    stop("Duplicated metadata sample IDs found: ", paste(head(dup, 20), collapse = ", "))
  }

  meta_dt
}

as_clean_numeric <- function(x) {
  x <- as.character(x)
  x[x %in% c("", "NA", "N/A", "na", "n/a", "NULL", "null")] <- NA_character_
  suppressWarnings(as.numeric(x))
}

make_safe_factor <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "N/A", "na", "n/a", "NULL", "null")] <- NA_character_
  factor(make.names(x))
}

add_analysis_metadata <- function(meta_dt, args) {
  if (!(args$tissue_col %in% names(meta_dt))) stop("Tissue column not found: ", args$tissue_col)
  if (!(args$cpg_col %in% names(meta_dt))) stop("CPG column not found: ", args$cpg_col)

  tissue_raw <- toupper(trimws(as.character(meta_dt[[args$tissue_col]])))
  tissue_raw[tissue_raw %in% c("", "NA", "N/A")] <- NA_character_

  meta_dt[, tissue_type := fifelse(
    tissue_raw %in% c("T", "TUMOR", "TUMOUR", "PRIMARY_TUMOR"), "Tumor",
    fifelse(tissue_raw %in% c("N", "NAT", "NT", "NORMAL", "ADJACENT", "NORMAL_ADJACENT"), "Normal", NA_character_)
  )]

  meta_dt[, CPG_value := as_clean_numeric(get(args$cpg_col))]

  if (args$smoking_col %in% names(meta_dt)) {
    sm <- trimws(as.character(meta_dt[[args$smoking_col]]))
    sm[sm %in% c("", "NA", "N/A", "na", "n/a")] <- NA_character_
    sm_lower <- tolower(sm)
    meta_dt[, smoking_code := suppressWarnings(as.numeric(sm))]
    meta_dt[, smoking_group := fifelse(
      smoking_code == 0 | grepl("never|nsk|non", sm_lower), "never",
      fifelse(smoking_code == 1 | grepl("former|ex", sm_lower), "former",
      fifelse(smoking_code == 2 | grepl("current", sm_lower), "current", NA_character_))
    )]
  } else {
    warning("Smoking column not found: ", args$smoking_col)
    meta_dt[, smoking_code := NA_real_]
    meta_dt[, smoking_group := NA_character_]
  }

  if (args$stage_col %in% names(meta_dt)) {
    meta_dt[, Stage_clean := as.character(get(args$stage_col))]
    meta_dt[Stage_clean %in% c("", "NA", "N/A", "na", "n/a"), Stage_clean := NA_character_]
    meta_dt[, Stage_clean := factor(make.names(Stage_clean))]
  } else {
    meta_dt[, Stage_clean := factor(NA_character_)]
  }

  if (args$project_col %in% names(meta_dt)) {
    meta_dt[, Project_clean := as.character(get(args$project_col))]
    meta_dt[Project_clean %in% c("", "NA", "N/A", "na", "n/a"), Project_clean := NA_character_]
    meta_dt[, Project_clean := factor(make.names(Project_clean))]
  } else {
    meta_dt[, Project_clean := factor(NA_character_)]
  }

  tumor_cpg <- meta_dt[tissue_type == "Tumor" & !is.na(CPG_value), CPG_value]
  if (length(tumor_cpg) >= 2) {
    cpg_cut <- median(tumor_cpg, na.rm = TRUE)
    meta_dt[, CPG_cutoff_used := cpg_cut]
    meta_dt[, CPG_group := fifelse(is.na(CPG_value), NA_character_, fifelse(CPG_value > cpg_cut, "high", "low"))]
    meta_dt[, CPG_group := factor(CPG_group, levels = c("low", "high"))]
    meta_dt[, CPG_z := as.numeric(scale(CPG_value))]
  } else {
    meta_dt[, CPG_cutoff_used := NA_real_]
    meta_dt[, CPG_group := factor(NA_character_, levels = c("low", "high"))]
    meta_dt[, CPG_z := NA_real_]
  }

  meta_dt[, tissue_type := factor(tissue_type, levels = c("Normal", "Tumor"))]
  meta_dt[, smoking_group := factor(smoking_group, levels = c("never", "former", "current"))]

  meta_dt
}

round_counts <- function(mat, method) {
  mat[is.na(mat)] <- 0
  mat[mat < 0] <- 0
  if (identical(method, "floor")) {
    out <- floor(mat)
  } else if (identical(method, "ceiling") || identical(method, "ceil")) {
    out <- ceiling(mat)
  } else {
    out <- round(mat)
  }
  storage.mode(out) <- "integer"
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
project_dir <- normalizePath(args$project_dir, mustWork = FALSE)
if (!dir.exists(project_dir)) stop("Project directory does not exist: ", project_dir)

outdir <- if (grepl("^/", args$outdir)) args$outdir else file.path(project_dir, args$outdir)
prep_dir <- file.path(outdir, "00_prepared")
qc_dir <- file.path(outdir, "QC")
dir.create(prep_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

expr_path <- resolve_expr_path(project_dir, args$expr)
meta_path <- resolve_meta_path(project_dir, args$meta)
if (is.na(expr_path)) stop("Could not find expression input. Use --expr /path/to/expression.rds|csv|tsv")
if (is.na(meta_path)) stop("Could not find metadata input. Use --meta /path/to/meta.rds|csv|tsv")

message2("Project directory: ", project_dir)
message2("Expression input: ", expr_path)
message2("Metadata input: ", meta_path)
message2("Output directory: ", outdir)

expr_raw <- read_any_table(expr_path)
meta_raw <- read_any_table(meta_path)

expr_pre <- prepare_expression_dt(expr_raw, args)
expr_dt <- expr_pre$dt
meta_dt <- prepare_metadata_dt(meta_raw, args)
if (is.null(args$cpg_col)) {
  args$cpg_col <- "CPG"
  if (!("CPG" %in% names(meta_dt)) && "NCP" %in% names(meta_dt)) {
    args$cpg_col <- "NCP"
    message2("Using legacy metadata column '", args$cpg_col, "' for CPG.")
  }
}
meta_dt <- add_analysis_metadata(meta_dt, args)

expr_samples <- setdiff(names(expr_dt), "Gene_Symbol")
meta_samples <- as.character(meta_dt[[args$sample_col]])
matched_samples <- meta_samples[meta_samples %in% expr_samples]

only_expr <- setdiff(expr_samples, meta_samples)
only_meta <- setdiff(meta_samples, expr_samples)

sample_overlap <- data.table(
  metric = c("expression_samples", "metadata_samples", "overlap", "only_in_expression", "only_in_metadata"),
  n = c(length(expr_samples), length(meta_samples), length(matched_samples), length(only_expr), length(only_meta))
)
fwrite(sample_overlap, file.path(qc_dir, "sample_overlap_summary.tsv"), sep = "\t")
fwrite(data.table(sample = only_expr), file.path(qc_dir, "samples_only_in_expression.tsv"), sep = "\t")
fwrite(data.table(sample = only_meta), file.path(qc_dir, "samples_only_in_metadata.tsv"), sep = "\t")

if (length(matched_samples) < 2) stop("Fewer than 2 matched samples. Check sample names.")

meta_matched <- meta_dt[match(matched_samples, meta_dt[[args$sample_col]])]
stopifnot(identical(as.character(meta_matched[[args$sample_col]]), matched_samples))

mat_expected <- as.matrix(expr_dt[, ..matched_samples])
rownames(mat_expected) <- expr_dt$Gene_Symbol
mat_int <- round_counts(mat_expected, args$round_method)

# Drop genes with duplicated or missing row names just in case.
keep_gene <- !is.na(rownames(mat_int)) & rownames(mat_int) != ""
mat_int <- mat_int[keep_gene, , drop = FALSE]
mat_expected <- mat_expected[keep_gene, , drop = FALSE]

saveRDS(mat_int, file.path(prep_dir, "integer_counts_gene_symbol.rds"))
saveRDS(mat_expected, file.path(prep_dir, "expected_counts_gene_symbol.rds"))
saveRDS(meta_matched, file.path(prep_dir, "metadata_matched_prepared.rds"))

fwrite(meta_matched, file.path(prep_dir, "metadata_matched_prepared.tsv"), sep = "\t")

if (truthy(args$write_integer_tsv)) {
  count_dt <- as.data.table(mat_int, keep.rownames = "Gene_Symbol")
  fwrite(count_dt, file.path(prep_dir, "integer_counts_gene_symbol.tsv.gz"), sep = "\t")
}

analysis_summary <- rbindlist(list(
  data.table(metric = "n_genes_after_symbol_collapse", value = as.character(nrow(expr_dt))),
  data.table(metric = "n_matched_samples", value = as.character(length(matched_samples))),
  data.table(metric = "n_tumor_samples", value = as.character(meta_matched[tissue_type == "Tumor", .N])),
  data.table(metric = "n_normal_samples", value = as.character(meta_matched[tissue_type == "Normal", .N])),
  data.table(metric = "n_missing_tissue_type", value = as.character(meta_matched[is.na(tissue_type), .N])),
  data.table(metric = "cpg_col", value = args$cpg_col),
  data.table(metric = "cpg_median_cutoff_among_tumors", value = as.character(unique(na.omit(meta_matched$CPG_cutoff_used))[1])),
  data.table(metric = "n_tumor_CPG_high", value = as.character(meta_matched[tissue_type == "Tumor" & CPG_group == "high", .N])),
  data.table(metric = "n_tumor_CPG_low", value = as.character(meta_matched[tissue_type == "Tumor" & CPG_group == "low", .N])),
  data.table(metric = "n_tumor_never_high_CPG", value = as.character(meta_matched[tissue_type == "Tumor" & smoking_group == "never" & CPG_group == "high", .N])),
  data.table(metric = "n_tumor_never_low_CPG", value = as.character(meta_matched[tissue_type == "Tumor" & smoking_group == "never" & CPG_group == "low", .N]))
), use.names = TRUE, fill = TRUE)
fwrite(analysis_summary, file.path(qc_dir, "analysis_input_summary.tsv"), sep = "\t")

if ("tissue_type" %in% names(meta_matched)) {
  fwrite(meta_matched[, .N, by = .(tissue_type)], file.path(qc_dir, "tissue_type_counts.tsv"), sep = "\t")
}
if ("smoking_group" %in% names(meta_matched)) {
  fwrite(meta_matched[, .N, by = .(tissue_type, smoking_group, CPG_group)], file.path(qc_dir, "tissue_smoking_CPG_counts.tsv"), sep = "\t")
}

message2("Done preparing counts and metadata.")
message2("Integer counts RDS: ", file.path(prep_dir, "integer_counts_gene_symbol.rds"))
message2("Metadata RDS: ", file.path(prep_dir, "metadata_matched_prepared.rds"))
message2("QC summary: ", file.path(qc_dir, "analysis_input_summary.tsv"))
