#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Per-SNP heterogeneity between two pQTL studies (fixed-effect meta-analysis, Cochran's Q, I^2),
# summarised per protein: number of SNPs, number with Q p < 0.05, median I^2.
#
# Usage:
#   Rscript Heterogenity_I2_Q_pQTLs.R            # all chunks listed in META_FILES
#   Rscript Heterogenity_I2_Q_pQTLs.R aa ab      # selected chunks (x<chunk> files)
#
# Study-specific: input/output paths below are the original HPC paths (Qing Li).
#
# Fixed 2026-12:
#   * Allele alignment checked both alleles. The original flipped a study's beta whenever its effect
#     allele differed from the counted allele, without checking that the other allele matched, so SNPs
#     with mismatched (or strand-swapped) alleles were "aligned" wrongly. Each study's effect allele
#     must now be one of the variant's two alleles, and the counted allele must be the other one or
#     the same one; anything else is dropped and counted (n_allele_mismatch).
#     The allele pair comes from OTHER_ALLELE_COLS if set, otherwise from an ID of the form
#     chr:pos:ref:alt (":" or "_" separated).
#   * Proteins were taken from the union of `entrezgenesymbol` and `Gene_Name`, but rows were then
#     selected on `entrezgenesymbol` only, so proteins named only in `Gene_Name` got zero rows and
#     mapply() failed. Rows now match a protein through either column.
#   * One metafor::rma() call per SNP replaced by the closed-form fixed-effect estimates, which are
#     identical for k = 2 studies (checked against metafor in tests/check_heterogeneity_closed_form.R):
#       w_i = 1/se_i^2, beta = sum(w b)/sum(w), se = 1/sqrt(sum w),
#       Q = sum w (b - beta)^2 (df = 1), I^2 = max(0, (Q - df)/Q) * 100.
#   * Per-SNP results are also written (one file per chunk), not only the per-protein summary.
# Interpretation: SNPs in a protein's region are in LD, so "fraction with Q p < 0.05" is descriptive,
# not a test. With k = 2 studies, I^2 is very imprecise; report it for lead pQTLs, not as a verdict.
# -----------------------------------------------------------------------------
suppressMessages(library(data.table))

IN_DIR  <- Sys.getenv("HET_IN_DIR", "/path/to/Proteomics/meta_res_hg38_rmnocommon")
OUT_DIR <- Sys.getenv("HET_OUT_DIR", file.path(IN_DIR, "Cochran_Q"))
META_FILES <- c("aa","ab","ac","ad","ae","af","ag","ah","ai","aj","ak","al","am","an",
                "ao","ap","aq","ar","as","at","au","av","aw","ax","ay","az",
                "ba","bb","bc","bd","be","bf","bg","bh","bi")
# Columns. Study 1: A1 / BETA / SE.  Study 2: effectAllele / Beta / SE.1.
COLS <- list(id = "ID", counted = "Counted_allele_in_regression",
             ea1 = "A1", beta1 = "BETA", se1 = "SE",
             ea2 = "effectAllele", beta2 = "Beta", se2 = "SE.1")
# Set to the other-allele column of each study if the files have them, e.g. c("A2", "otherAllele").
# NULL: take both alleles from the ID (chr:pos:ref:alt).
OTHER_ALLELE_COLS <- NULL

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) META_FILES <- args
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

complement <- function(x) chartr("ACGT", "TGCA", x)

# Closed-form two-study fixed-effect meta-analysis (vectorised over SNPs).
fe_two <- function(b1, se1, b2, se2) {
  w1 <- 1 / se1^2; w2 <- 1 / se2^2
  beta <- (w1 * b1 + w2 * b2) / (w1 + w2)
  se <- 1 / sqrt(w1 + w2)
  Q <- w1 * (b1 - beta)^2 + w2 * (b2 - beta)^2
  data.table(beta_FE = beta, se_FE = se, z_FE = beta / se,
             p_FE = 2 * pnorm(-abs(beta / se)),
             Q = Q, Q_p = pchisq(Q, df = 1, lower.tail = FALSE),
             I2 = ifelse(Q > 0, pmax(0, (Q - 1) / Q) * 100, 0))
}

# Sign (+1 / -1) that puts an effect estimated for `ea` onto the counted allele, or NA when the
# alleles do not agree. `pair_a`/`pair_b` are the variant's two alleles.
align_sign <- function(ea, counted, pair_a, pair_b) {
  ea <- toupper(ea); counted <- toupper(counted); pair_a <- toupper(pair_a); pair_b <- toupper(pair_b)
  in_pair <- function(x) (x == pair_a | x == pair_b)
  ok <- in_pair(ea) & in_pair(counted) & pair_a != pair_b
  s <- ifelse(ea == counted, 1, -1)
  s[!ok | is.na(ok)] <- NA_real_
  s
}

allele_pair <- function(dt) {
  if (!is.null(OTHER_ALLELE_COLS)) {
    # Study-specific pairs; both must describe the same two alleles.
    p1 <- cbind(dt[[COLS$ea1]], dt[[OTHER_ALLELE_COLS[1]]])
    p2 <- cbind(dt[[COLS$ea2]], dt[[OTHER_ALLELE_COLS[2]]])
    same <- (toupper(p1[, 1]) == toupper(p2[, 1]) & toupper(p1[, 2]) == toupper(p2[, 2])) |
            (toupper(p1[, 1]) == toupper(p2[, 2]) & toupper(p1[, 2]) == toupper(p2[, 1]))
    return(list(a = ifelse(same, p1[, 1], NA), b = ifelse(same, p1[, 2], NA)))
  }
  parts <- tstrsplit(gsub(":", "_", dt[[COLS$id]], fixed = TRUE), "_", fixed = TRUE)
  if (length(parts) < 4) stop("IDs are not chr:pos:ref:alt; set OTHER_ALLELE_COLS")
  list(a = parts[[3]], b = parts[[4]])
}

for (meta_file in META_FILES) {
  meta_df <- fread(file.path(IN_DIR, paste0("x", meta_file)))
  meta_df <- meta_df[Tag == "meta"]                       # pQTLs present in both datasets
  sym1 <- ifelse(grepl("nocommon", meta_df$entrezgenesymbol), NA, meta_df$entrezgenesymbol)
  sym2 <- ifelse(grepl("nocommon", meta_df$Gene_Name), NA, meta_df$Gene_Name)
  meta_df[, Protein := fifelse(!is.na(sym1) & sym1 != "", sym1, sym2)]
  meta_df <- meta_df[!is.na(Protein) & Protein != ""]

  for (k in c("beta1", "se1", "beta2", "se2")) set(meta_df, j = COLS[[k]], value = as.numeric(meta_df[[COLS[[k]]]]))
  pair <- allele_pair(meta_df)
  s1 <- align_sign(meta_df[[COLS$ea1]], meta_df[[COLS$counted]], pair$a, pair$b)
  s2 <- align_sign(meta_df[[COLS$ea2]], meta_df[[COLS$counted]], pair$a, pair$b)
  meta_df[, `:=`(beta1_count_allele = s1 * get(COLS$beta1), se1_count_allele = get(COLS$se1),
                 beta2_count_allele = s2 * get(COLS$beta2), se2_count_allele = get(COLS$se2))]
  usable <- with(meta_df, is.finite(beta1_count_allele) & is.finite(beta2_count_allele) &
                   is.finite(se1_count_allele) & se1_count_allele > 0 &
                   is.finite(se2_count_allele) & se2_count_allele > 0)
  meta_df[, allele_mismatch := is.na(s1) | is.na(s2)]

  res <- cbind(meta_df[usable, .(Protein, ID = get(COLS$id), Counted_allele = get(COLS$counted),
                                 beta1_count_allele, se1_count_allele, beta2_count_allele, se2_count_allele)],
               meta_df[usable, fe_two(beta1_count_allele, se1_count_allele, beta2_count_allele, se2_count_allele)])
  fwrite(res, file.path(OUT_DIR, paste0("x", meta_file, ".per_snp.csv.gz")))

  summary_dt <- merge(
    meta_df[, .(n_rows = .N, n_allele_mismatch = sum(allele_mismatch)), by = Protein],
    res[, .(NSNPs = .N, `N_Qp<0.05` = sum(Q_p < 0.05), Median_I2 = median(I2)), by = Protein],
    by = "Protein", all.x = TRUE)
  summary_dt[is.na(NSNPs), `:=`(NSNPs = 0L, `N_Qp<0.05` = 0L)]
  fwrite(summary_dt, file.path(OUT_DIR, paste0("x", meta_file, ".csv")))
  cat("Finished x", meta_file, ": ", nrow(summary_dt), " proteins, ", nrow(res), " SNPs, ",
      sum(meta_df$allele_mismatch), " allele mismatches dropped\n", sep = "")
}
