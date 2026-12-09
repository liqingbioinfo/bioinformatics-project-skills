#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Two-sample Mendelian randomization: molecular exposures (e.g. pQTL summary statistics, one file
# per protein) -> one outcome GWAS. Cis, trans and cis+trans instrument sets are analysed separately.
#
# Usage:
#   Rscript run_mr.R --config config/mr.example.yaml
#
# Provenance: configuration-driven rewrite by Qing (Leah) Li (2026-12) of the external MR pipeline
# in External_Original/MR-V1.decode.r + MR-support-V1.r (kept unchanged; the copy used in the
# cancer analyses differed only in file paths). Kept from it:
#   per-locus alignment of exposure and outcome to the reference-panel alleles; removal of
#   strand-ambiguous SNPs; PLINK clumping per locus (r2 0.001, 10 Mb) against a 1000G panel;
#   P < 5e-8 instrument threshold; Wald ratio for one instrument, IVW for two or more.
# Changed:
#   * all paths and thresholds come from the YAML config;
#   * SNPs whose alleles match the reference on neither strand are now removed (the original kept
#     them, unflipped);
#   * instruments are filtered at the P threshold before clumping. PLINK clumps greedily from the
#     most significant variant, so the set of significant index variants is the same as clumping
#     everything and filtering afterwards, but faster;
#   * a locus without usable SNPs no longer re-uses the previous locus's instruments;
#   * outcome rows are dropped only for missing values in the columns MR uses;
#   * added: instrument F-statistics, Cochran's Q, and (with >= 3 instruments) MR-Egger with its
#     intercept and the weighted median, plus per-SNP instrument and harmonization QC tables.
# Added 2026-12 (second revision, not yet run):
#   * MR-Steiger directionality. Per instrument, the variance explained in exposure and outcome is
#     r2 = z^2 / (z^2 + N - 2) (t-statistic approximation; on the observed scale for a binary outcome,
#     which is conservative for the Steiger test). Instruments explaining more outcome than exposure
#     variance (wrong direction) are removed when STEIGER.filter is true; the per-set Steiger test
#     (Fisher z of the summed r2, independent samples) is reported. Needs EXPOSURES.N / OUTCOME.N or
#     N columns.
#   * Multiple-testing correction across exposures: Bonferroni P and BH FDR for the main estimate
#     (Wald ratio or IVW), computed separately for each instrument set.
# Validation status: the first revision was run end-to-end on simulated data with PLINK 1.9 (test
# script not present in this folder; see README). The Steiger and multiple-testing additions have
# not been run. Not yet re-run on the original deCODE / UKB-PPP cancer analyses.
# -----------------------------------------------------------------------------
suppressMessages({
  library(yaml)
  library(data.table)
  library(TwoSampleMR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2 || args[1] != "--config") stop("Usage: Rscript run_mr.R --config <config.yaml>")
cfg <- yaml::read_yaml(args[2])
ins <- cfg$INSTRUMENTS
sens <- cfg$SENSITIVITY
steiger_cfg <- cfg$STEIGER
if (is.null(steiger_cfg)) steiger_cfg <- list(enabled = FALSE)
steiger_on <- isTRUE(steiger_cfg$enabled)
out_dir <- cfg$OUTPUT$dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tmp_dir <- file.path(out_dir, "tmp_clump")
dir.create(tmp_dir, showWarnings = FALSE)

rename_cols <- function(dt, map) {
  map <- unlist(map)
  missing <- setdiff(unname(map), names(dt))
  if (length(missing)) stop("Columns not found: ", paste(missing, collapse = ", "))
  setnames(dt, old = unname(map), new = names(map))
  dt
}
complement <- function(x) chartr("ACGT", "TGCA", toupper(x))

# Align a table to the reference panel alleles (bim A1 = V5, A2 = V6). BETA then refers to the bim A1.
align_to_reference <- function(dt, bim) {
  r1 <- bim$V5[match(dt$SNP, bim$V2)]; r2 <- bim$V6[match(dt$SNP, bim$V2)]
  a1 <- toupper(dt$A1); a2 <- toupper(dt$A2)
  ambiguous <- (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") | (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
  same <- (a1 == r1 & a2 == r2) | (a1 == complement(r1) & a2 == complement(r2))
  flip <- (a1 == r2 & a2 == r1) | (a1 == complement(r2) & a2 == complement(r1))
  dt[flip, BETA := -BETA]
  dt[, `:=`(A1 = r1, A2 = r2)]
  list(dt = dt, keep = !ambiguous & (same | flip), ambiguous = ambiguous, flip = flip & !ambiguous)
}

# PLINK 1.9 clumping of one locus against the reference panel (as clumping.iv() in the original).
clump_locus <- function(ss, chrom, tag) {
  if (nrow(ss) == 0) return(character(0))
  if (nrow(ss) == 1) return(ss$SNP)
  prefix <- file.path(tmp_dir, tag)
  fwrite(ss[, .(SNP)], paste0(prefix, ".snps"), col.names = FALSE)
  fwrite(ss[, .(SNP, P)], paste0(prefix, ".assoc"), sep = "\t")
  bfile <- gsub("{chrom}", chrom, cfg$REFERENCE_PANEL$bfile_template, fixed = TRUE)
  system2(cfg$SOFTWARE$plink, c("--bfile", bfile, "--extract", paste0(prefix, ".snps"),
                                "--clump", paste0(prefix, ".assoc"),
                                "--clump-p1", ins$p_threshold, "--clump-p2", 1,
                                "--clump-r2", ins$clump_r2, "--clump-kb", ins$clump_kb,
                                "--out", prefix), stdout = FALSE, stderr = FALSE)
  f <- paste0(prefix, ".clumped")
  if (!file.exists(f) || file.size(f) == 0) return(character(0))
  fread(f)$SNP
}

estimate <- function(x) {
  n <- nrow(x)
  na_row <- function(method) data.table(method = method, nsnp = n, b = NA_real_, se = NA_real_, pval = NA_real_)
  if (n == 0) return(list(main = na_row("none"), extra = list()))
  if (n == 1) {
    w <- mr_wald_ratio(x$b_exp, x$b_out, x$se_exp, x$se_out)
    return(list(main = data.table(method = "Wald ratio", nsnp = 1, b = w$b, se = w$se, pval = w$pval), extra = list()))
  }
  ivw <- mr_ivw(x$b_exp, x$b_out, x$se_exp, x$se_out)
  res <- data.table(method = "IVW", nsnp = n, b = ivw$b, se = ivw$se, pval = ivw$pval)
  extra <- list(Q = ivw$Q, Q_df = ivw$Q_df, Q_pval = ivw$Q_pval)
  if (n >= sens$min_snps_for_sensitivity) {
    if (isTRUE(sens$weighted_median)) {
      wm <- mr_weighted_median(x$b_exp, x$b_out, x$se_exp, x$se_out, parameters = default_parameters())
      res <- rbind(res, data.table(method = "Weighted median", nsnp = n, b = wm$b, se = wm$se, pval = wm$pval))
    }
    if (isTRUE(sens$mr_egger)) {
      eg <- mr_egger_regression(x$b_exp, x$b_out, x$se_exp, x$se_out)
      res <- rbind(res, data.table(method = "MR Egger", nsnp = n, b = eg$b, se = eg$se, pval = eg$pval))
      extra <- c(extra, list(egger_intercept = eg$b_i, egger_intercept_se = eg$se_i, egger_intercept_pval = eg$pval_i))
    }
  }
  list(main = res, extra = extra)
}

# MR-Steiger directionality. r2 per instrument from the t-statistic: r2 = z^2 / (z^2 + N - 2).
# Per SNP, an instrument is "correct direction" when r2_exp > r2_out. The set-level test compares the
# summed r2 with Fisher's z for two independent correlations (as TwoSampleMR::mr_steiger).
steiger <- function(x) {
  na <- list(x = x, n_removed = NA_integer_, r2_exp = NA_real_, r2_out = NA_real_, correct = NA, pval = NA_real_)
  if (!steiger_on || nrow(x) == 0) return(na)
  r2 <- function(b, se, n) { z2 <- (b / se)^2; z2 / (z2 + n - 2) }
  x[, `:=`(r2_exp = r2(b_exp, se_exp, n_exp), r2_out = r2(b_out, se_out, n_out))]
  x[, steiger_dir := r2_exp > r2_out]
  n_removed <- 0L
  if (isTRUE(steiger_cfg$filter)) {
    n_removed <- sum(!x$steiger_dir, na.rm = TRUE)
    x <- x[steiger_dir %in% TRUE]
  }
  if (nrow(x) == 0) return(modifyList(na, list(x = x, n_removed = n_removed)))
  s_exp <- sum(x$r2_exp); s_out <- sum(x$r2_out)
  n_e <- median(x$n_exp); n_o <- median(x$n_out)
  zd <- (atanh(sqrt(s_exp)) - atanh(sqrt(s_out))) / sqrt(1 / (n_e - 3) + 1 / (n_o - 3))
  list(x = x, n_removed = n_removed, r2_exp = s_exp, r2_out = s_out, correct = s_exp > s_out,
       pval = 2 * pnorm(-abs(zd)))
}

# ---- outcome ------------------------------------------------------------------
outcome <- rename_cols(fread(cfg$OUTCOME$file), cfg$OUTCOME$columns)
outcome <- outcome[!is.na(SNP) & !is.na(A1) & !is.na(A2) & !is.na(BETA) & !is.na(SE)]
if (!"N" %in% names(outcome)) outcome[, N := if (is.null(cfg$OUTCOME$N)) NA_real_ else as.numeric(cfg$OUTCOME$N)]
outcome <- outcome[!duplicated(SNP), .(SNP, A1, A2, BETA = as.numeric(BETA), SE = as.numeric(SE), N = as.numeric(N))]
if (steiger_on && all(is.na(outcome$N))) stop("STEIGER.enabled needs OUTCOME.N or an N column in OUTCOME.columns")

# ---- exposures ----------------------------------------------------------------
exp_files <- list.files(cfg$EXPOSURES$dir, pattern = cfg$EXPOSURES$file_pattern, full.names = TRUE)
if (length(exp_files) == 0) stop("No exposure files matching '", cfg$EXPOSURES$file_pattern, "' in ", cfg$EXPOSURES$dir)
bim_cache <- list()
get_bim <- function(chrom) {
  key <- as.character(chrom)
  if (is.null(bim_cache[[key]])) {
    bim_cache[[key]] <<- fread(paste0(gsub("{chrom}", chrom, cfg$REFERENCE_PANEL$bfile_template, fixed = TRUE), ".bim"), header = FALSE)
  }
  bim_cache[[key]]
}

results <- list(); instruments <- list(); qc <- list()
for (f in exp_files) {
  exposure <- sub(cfg$EXPOSURES$file_pattern, "", basename(f))
  message("Exposure: ", exposure)
  ex0 <- rename_cols(fread(f), cfg$EXPOSURES$columns)
  ex0 <- ex0[!duplicated(SNP)]
  ex0[, `:=`(BETA = as.numeric(BETA), SE = as.numeric(SE), P = as.numeric(P))]
  if (!"N" %in% names(ex0)) ex0[, N := if (is.null(cfg$EXPOSURES$N)) NA_real_ else as.numeric(cfg$EXPOSURES$N)]
  ex0[, N := as.numeric(N)]
  if (steiger_on && all(is.na(ex0$N))) stop("STEIGER.enabled needs EXPOSURES.N or an N column in EXPOSURES.columns")
  if (!"LOCI" %in% names(ex0)) ex0[, LOCI := CHR]   # no locus column: one locus per chromosome
  if ("CIS" %in% names(ex0)) {
    ex0[, CIS := as.logical(toupper(as.character(CIS)))]
  } else if (any(unlist(ins$sets) %in% c("Cis", "Trans"))) {
    stop("Instrument sets Cis/Trans need a CIS (TRUE/FALSE) column in ", basename(f))
  }

  for (focus in unlist(ins$sets)) {
    ex <- switch(focus, Cis = ex0[CIS == TRUE], Trans = ex0[CIS == FALSE], CisTrans = ex0,
                 stop("Unknown instrument set: ", focus))
    if (nrow(ex) == 0) next
    harmonized <- list(); ivs <- character(0)
    counts <- c(n_common = 0, n_ambiguous = 0, n_mismatch = 0, n_flipped_exposure = 0, n_flipped_outcome = 0)
    for (locus in unique(ex$LOCI)) {
      e <- ex[LOCI == locus]
      chrom <- e$CHR[1]
      bim <- get_bim(chrom)
      common <- Reduce(intersect, list(e$SNP, outcome$SNP, bim$V2))
      if (length(common) == 0) next
      e <- copy(e[SNP %in% common]); o <- copy(outcome[SNP %in% common])
      setkey(e, SNP); setkey(o, SNP)
      qe <- align_to_reference(e, bim); qo <- align_to_reference(o, bim)
      keep <- qe$keep & qo$keep
      ambiguous <- qe$ambiguous | qo$ambiguous
      counts <- counts + c(length(common), sum(ambiguous), sum(!keep & !ambiguous),
                           sum(qe$flip & keep), sum(qo$flip & keep))
      e <- qe$dt[keep]; o <- qo$dt[keep]
      harmonized[[as.character(locus)]] <- data.table(SNP = e$SNP, LOCI = locus, CHR = chrom, effect_allele = e$A1,
                                                      other_allele = e$A2, b_exp = e$BETA, se_exp = e$SE, p_exp = e$P,
                                                      n_exp = e$N, b_out = o$BETA, se_out = o$SE, n_out = o$N)
      sig <- e[P < as.numeric(ins$p_threshold)]
      ivs <- c(ivs, clump_locus(sig, chrom, paste(exposure, focus, locus, sep = "_")))
    }
    h <- rbindlist(harmonized)
    x <- if (nrow(h)) h[SNP %in% ivs] else h
    if (nrow(x)) x[, F_stat := (b_exp / se_exp)^2]
    st <- steiger(x)
    x <- st$x
    est <- estimate(x)
    extra <- est$extra
    results[[length(results) + 1]] <- cbind(
      data.table(outcome = cfg$OUTCOME$name, exposure_source = cfg$EXPOSURES$name, exposure = exposure, instrument_set = focus),
      est$main,
      data.table(mean_F = if (nrow(x)) mean(x$F_stat) else NA_real_, min_F = if (nrow(x)) min(x$F_stat) else NA_real_,
                 Q = if (is.null(extra$Q)) NA_real_ else extra$Q, Q_pval = if (is.null(extra$Q_pval)) NA_real_ else extra$Q_pval,
                 egger_intercept = if (is.null(extra$egger_intercept)) NA_real_ else extra$egger_intercept,
                 egger_intercept_pval = if (is.null(extra$egger_intercept_pval)) NA_real_ else extra$egger_intercept_pval,
                 n_steiger_removed = st$n_removed, steiger_r2_exp = st$r2_exp, steiger_r2_out = st$r2_out,
                 steiger_correct_direction = st$correct, steiger_pval = st$pval,
                 instruments = paste(x$SNP, collapse = ";")))
    if (nrow(x)) instruments[[length(instruments) + 1]] <- cbind(data.table(exposure = exposure, instrument_set = focus), x)
    qc[[length(qc) + 1]] <- data.table(exposure = exposure, instrument_set = focus, t(counts),
                                        n_harmonized = nrow(h), n_steiger_removed = st$n_removed,
                                        n_instruments = nrow(x))
  }
  unlink(list.files(tmp_dir, pattern = paste0("^", exposure, "_"), full.names = TRUE))
}

prefix <- file.path(out_dir, paste0(cfg$OUTCOME$name, "_", cfg$EXPOSURES$name))
res_all <- rbindlist(results, fill = TRUE)
# Multiple testing across exposures: main estimate only (Wald ratio for 1 instrument, IVW for >= 2),
# separately per instrument set. Sensitivity rows (weighted median, MR-Egger) are not corrected.
res_all[, main_estimate := method %in% c("Wald ratio", "IVW") & is.finite(pval)]
res_all[, `:=`(n_tests = NA_integer_, p_bonferroni = NA_real_, q_fdr_bh = NA_real_)]
res_all[main_estimate == TRUE, `:=`(n_tests = .N, p_bonferroni = pmin(1, pval * .N),
                                    q_fdr_bh = p.adjust(pval, method = "BH")), by = instrument_set]
fwrite(res_all, paste0(prefix, ".mr_results.tsv"), sep = "\t")
fwrite(rbindlist(instruments, fill = TRUE), paste0(prefix, ".instruments.tsv"), sep = "\t")
fwrite(rbindlist(qc, fill = TRUE), paste0(prefix, ".harmonization_qc.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), paste0(prefix, ".sessionInfo.txt"))
message("Done: ", prefix, ".{mr_results,instruments,harmonization_qc}.tsv")
