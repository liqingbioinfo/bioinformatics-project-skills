#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# GWAS x molecular-QTL colocalization (coloc.abf), one QTL dataset per run.
#
# Usage:
#   Rscript coloc_gwas_xqtl.R --config config/coloc_gwas_xqtl.example.yaml --dataset eQTLs_UVA
#
# Provenance: written by Qing (Leah) Li. Configuration-driven version of the HPC script kept,
# unchanged, at Archive/coloc_gwas_xqtl_pre_config.R. The analysis logic (allele matching, filters,
# minimum overlap, coloc.abf call, PP.H4 detail threshold, output layout) is unchanged. Changes
# made in 2026-12:
#   * paths, sample sizes, cell lists and thresholds come from the YAML config (no hard-coded paths);
#   * QTL datasets are chosen by name (--dataset) instead of numeric command-line indices;
#   * GWAS column names are mapped from the config (the original assumed SNP/A1/A2/BETA/SE/P/FRQ);
#   * coloc priors are passed explicitly (defaults equal coloc.abf's own defaults);
#   * QTL tables may be .parquet (needs the arrow package) or delimited text;
#   * fixes: 1:length() -> seq_along() so a cell with no phenotypes is skipped instead of failing;
#     output directories are created; the progress message counts phenotypes correctly.
# Validation status: parsed and run end-to-end on a small synthetic dataset only (see README).
# It has not been re-run on the original cohorts after the refactor.
# -----------------------------------------------------------------------------
suppressMessages({
  library(yaml)
  library(data.table)
  library(coloc)
})

# ---- command line -----------------------------------------------------------
parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (i == length(args)) stop("Missing value for --", key)
    out[[key]] <- args[i + 1]
    i <- i + 2
  }
  out
}
opt <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(opt$config) || is.null(opt$dataset)) {
  stop("Usage: Rscript coloc_gwas_xqtl.R --config <config.yaml> --dataset <QTL_DATASETS key>")
}
cfg <- yaml::read_yaml(opt$config)

script_dir <- (function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) dirname(normalizePath(f)) else getwd()
})()
support_script <- if (!is.null(cfg$SUPPORT_SCRIPT)) cfg$SUPPORT_SCRIPT else file.path(script_dir, "coloc_gwas_xqtl_support.R")
source(support_script)   # provides matching_xqtls_and_gwas()

fill_chrom <- function(template, chrom) gsub("{chrom}", chrom, template, fixed = TRUE)

ds <- cfg$QTL_DATASETS[[opt$dataset]]
if (is.null(ds)) stop("Dataset '", opt$dataset, "' not found under QTL_DATASETS in ", opt$config)
par <- cfg$COLOC
chroms <- unlist(cfg$CHROMS)

# ---- Step 1: coloc for every phenotype of one cell type ---------------------
coloc_TwoSamples_SS <- function(cell_qtl_df_pvar_df, gwas_df, cell, out_dir, qtl_sample_size,
                                gwas_type, gwas_n, flank_label_kb, par) {
  stash <- data.frame(cell = character(0), phenotype_id = character(0),
                      nsnps = numeric(0), PP.H0.abf = numeric(0), PP.H1.abf = numeric(0),
                      PP.H2.abf = numeric(0), PP.H3.abf = numeric(0), PP.H4.abf = numeric(0),
                      stringsAsFactors = FALSE)
  total_items <- unique(cell_qtl_df_pvar_df[["phenotype_id"]])
  for (i in seq_along(total_items)) {
    message(i, "/", length(total_items))
    pheno_item <- total_items[i]
    pheno_item_qtl_df <- cell_qtl_df_pvar_df[cell_qtl_df_pvar_df[["phenotype_id"]] == pheno_item, ]
    common_rs <- intersect(pheno_item_qtl_df[["variant_id"]], gwas_df[["SNP"]])
    pheno_item_qtl_df_common <- pheno_item_qtl_df[pheno_item_qtl_df[["variant_id"]] %in% common_rs, ]
    gwas_df_common <- gwas_df[gwas_df[["SNP"]] %in% common_rs, ]
    # tensorQTL column names -> harmonization names (REF = non-effect A2, ALT = effect A1)
    setnames(pheno_item_qtl_df_common,
             old = c("variant_id", "REF", "ALT", "slope", "slope_se", "pval_nominal"),
             new = c("SNP", "A2", "A1", "BETA", "SE", "P"), skip_absent = TRUE)
    match_xqtl_gwas <- matching_xqtls_and_gwas(as.data.frame(gwas_df_common),
                                               as.data.frame(pheno_item_qtl_df_common))
    coloc_res <- rep(NA_real_, 6)
    if (nrow(match_xqtl_gwas) > 0) {
      match_xqtl_gwas <- match_xqtl_gwas[order(match_xqtl_gwas$P_g), ]
      match_xqtl_gwas <- match_xqtl_gwas[!duplicated(match_xqtl_gwas$SNP), ]
      match_xqtl_gwas <- match_xqtl_gwas[!is.na(match_xqtl_gwas$BETA_x) & !is.na(match_xqtl_gwas$SE_x) &
                                         !is.na(match_xqtl_gwas$P_x) & !is.na(match_xqtl_gwas$maf), ]
      match_xqtl_gwas <- match_xqtl_gwas[match_xqtl_gwas$maf > 0 & match_xqtl_gwas$maf < 1, ]
    }
    if (nrow(match_xqtl_gwas) >= par$min_overlap_snps) {
      ds1 <- list(beta = match_xqtl_gwas$BETA_g, varbeta = (match_xqtl_gwas$SE_g)^2,
                  pvalues = match_xqtl_gwas$P_g, snp = match_xqtl_gwas$SNP,
                  type = gwas_type, N = gwas_n)
      ds2 <- list(beta = match_xqtl_gwas$BETA_x, varbeta = (match_xqtl_gwas$SE_x)^2,
                  pvalues = match_xqtl_gwas$P_x, snp = match_xqtl_gwas$SNP,
                  type = "quant", N = qtl_sample_size)
      result <- coloc.abf(ds1, ds2, MAF = match_xqtl_gwas$maf,
                          p1 = par$p1, p2 = par$p2, p12 = par$p12)
      coloc_res <- unlist(result$summary)
      if (coloc_res["PP.H4.abf"] > par$pp_h4_details_threshold) {
        fwrite(result$results, file.path(out_dir, paste0(pheno_item, ".coloc.details.csv")))
      }
    } else {
      message("Skipping ", pheno_item, ": fewer than ", par$min_overlap_snps, " overlapping SNPs.")
    }
    stash[nrow(stash) + 1, ] <- c(cell, pheno_item, coloc_res)
  }
  # File name keeps the original "<cell>coloc.<N>K.sum.csv" pattern.
  fwrite(stash, file.path(out_dir, paste0(cell, "coloc.", flank_label_kb, "K.sum.csv")))
}

# ---- Step 2: load GWAS summary statistics ----------------------------------
gw <- cfg$GWAS
gwas_df <- rbindlist(lapply(chroms, function(chrom) fread(fill_chrom(gw$file_template, chrom))), fill = TRUE)
if (isTRUE(gw$drop_first_column)) gwas_df[[1]] <- NULL  # original script dropped an unnamed index column (V1)
col_map <- unlist(gw$columns)                           # target name -> column in the file
setnames(gwas_df, old = unname(col_map), new = names(col_map))
missing_cols <- setdiff(c("SNP", "A1", "A2", "BETA", "SE", "P", "FRQ"), names(gwas_df))
if (length(missing_cols) > 0) stop("GWAS columns missing after mapping: ", paste(missing_cols, collapse = ", "))

# ---- Step 3: load variant alleles (pvar) used to attach REF/ALT to QTL variants
pvar_df <- rbindlist(lapply(chroms, function(chrom) fread(fill_chrom(ds$pvar_template, chrom))), fill = TRUE)
# pvar columns: #CHROM POS ID REF ALT

read_qtl <- function(path) {
  if (grepl("\\.parquet$", path)) {
    if (!requireNamespace("arrow", quietly = TRUE)) stop("Reading ", path, " needs the 'arrow' R package.")
    as.data.frame(arrow::read_parquet(path))
  } else {
    fread(path)
  }
}

# ---- Step 4: per cell type, load cis-QTL pairs and run coloc ----------------
out_dir <- file.path(cfg$OUTPUT$root, opt$dataset)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
flank_label_kb <- as.character(par$flank_label_bp / 1000)

for (cell in unlist(ds$cells)) {
  cell_qtl_list <- lapply(chroms, function(chrom) {
    f <- gsub("{cell}", cell, fill_chrom(ds$qtl_template, chrom), fixed = TRUE)
    if (file.exists(f)) read_qtl(f) else NULL
  })
  cell_qtl_df <- rbindlist(cell_qtl_list, fill = TRUE)
  if (nrow(cell_qtl_df) == 0) {
    message("No QTL files found for cell ", cell, "; skipping.")
    next
  }
  cell_qtl_df_pvar_df <- merge(cell_qtl_df, pvar_df[, c("ID", "REF", "ALT")],
                               by.x = "variant_id", by.y = "ID", all.x = TRUE)
  message("### coloc analyses ", cell, ": ", length(unique(cell_qtl_df_pvar_df[["phenotype_id"]])), " phenotypes")
  coloc_TwoSamples_SS(cell_qtl_df_pvar_df, gwas_df, cell, out_dir,
                      qtl_sample_size = ds$sample_size, gwas_type = gw$type, gwas_n = gw$sample_size,
                      flank_label_kb = flank_label_kb, par = par)
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
