#!/usr/bin/env Rscript
# Test for ../Heterogenity_I2_Q_pQTLs.R on a small synthetic chunk file.
#   Rscript tests/check_heterogeneity_closed_form.R      (run from heterogeneity/)
# Checks: (1) closed-form FE/Q/I2 equal metafor::rma(method = "FE") when metafor is installed;
# (2) allele alignment: flipped effect alleles are re-signed, mismatched alleles are dropped;
# (3) a protein named only in Gene_Name is analysed.
suppressMessages(library(data.table))
set.seed(1)
tmp <- tempfile("het_"); dir.create(tmp)
n <- 40
d <- data.table(
  ID = sprintf("chr1:%d:A:G", 1000 + seq_len(n)),
  Counted_allele_in_regression = "G",
  A1 = rep(c("G", "A"), length.out = n),             # study 1 reports either allele
  BETA = rnorm(n, 0.2, 0.05), SE = runif(n, 0.02, 0.06),
  effectAllele = "G", Beta = rnorm(n, 0.2, 0.05), SE.1 = runif(n, 0.02, 0.06),
  entrezgenesymbol = rep(c("PROT1", "nocommon"), each = n / 2),
  Gene_Name = rep(c("PROT1", "PROT2"), each = n / 2), Tag = "meta")
d[A1 == "A", BETA := -BETA]                          # same true effect, reported for the other allele
d[n, effectAllele := "T"]                            # allele mismatch -> dropped
fwrite(d, file.path(tmp, "xzz"))

script <- normalizePath("Heterogenity_I2_Q_pQTLs.R")
st <- system2("Rscript", c(script, "zz"), env = c(paste0("HET_IN_DIR=", tmp), paste0("HET_OUT_DIR=", tmp)))
stopifnot(st == 0)
s <- fread(file.path(tmp, "xzz.csv")); r <- fread(file.path(tmp, "xzz.per_snp.csv.gz"))
stopifnot(setequal(s$Protein, c("PROT1", "PROT2")))                     # (3)
stopifnot(s[Protein == "PROT2", n_allele_mismatch] == 1, nrow(r) == n - 1)  # (2) mismatch dropped
stopifnot(all(r$beta1_count_allele > 0))                                # (2) flipped rows re-signed
if (requireNamespace("metafor", quietly = TRUE)) {                      # (1)
  for (i in seq_len(nrow(r))) {
    m <- metafor::rma(yi = c(r$beta1_count_allele[i], r$beta2_count_allele[i]),
                      sei = c(r$se1_count_allele[i], r$se2_count_allele[i]), method = "FE")
    stopifnot(abs(coef(m) - r$beta_FE[i]) < 1e-8, abs(m$QE - r$Q[i]) < 1e-8,
              abs(m$QEp - r$Q_p[i]) < 1e-8, abs(m$I2 - r$I2[i]) < 1e-6)
  }
  cat("closed form matches metafor for", nrow(r), "SNPs\n")
} else cat("metafor not installed: skipped the metafor comparison\n")
cat("PASS\n")
