#!/usr/bin/env Rscript
# Simulated data to test run_mr.R end-to-end. Nothing here describes a real cohort.
#
# Usage: Rscript tests/make_synthetic_inputs.R <output_dir> <path_to_plink1.9>
#        Rscript run_mr.R --config <output_dir>/test_config.yaml
#
# Reference panel: 500 individuals, 4 LD blocks (3 on chr1, 1 on chr2), 15 SNPs each; SNPs within a
# block are strongly correlated, blocks are independent.
# Exposure PROT_A: cis signal in block 1, trans signals in blocks 2-4 -> after clumping expect one
# instrument per block: Cis = 1 (Wald ratio), Trans = 3 (IVW + Egger + weighted median),
# CisTrans = 4. True causal effect on the outcome = 0.3.
# Harmonization cases: 3 outcome SNPs reported on the other allele (must be flipped back),
# 1 strand-ambiguous SNP and 1 allele-mismatch SNP in block 2 (must be removed).
suppressMessages(library(data.table))
set.seed(42)
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]; plink <- a[2]
if (is.na(plink)) stop("Usage: Rscript make_synthetic_inputs.R <output_dir> <plink>")
dir.create(file.path(out, "exposures"), recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)

n <- 500; per_block <- 15
blocks <- data.table(block = 1:4, chr = c(1, 1, 1, 2), start = c(1e6, 3e7, 6e7, 2e7))
geno <- list(); map <- list()
for (b in seq_len(nrow(blocks))) {
  base <- rbinom(n, 2, 0.35)
  for (j in seq_len(per_block)) {
    g <- base
    idx <- sample(n, round(0.03 * n)); g[idx] <- rbinom(length(idx), 2, 0.35)   # ~97% concordant
    id <- sprintf("rs%d%02d", b, j)
    geno[[id]] <- g
    map[[id]] <- data.table(chr = blocks$chr[b], id = id, cm = 0, pos = blocks$start[b] + j * 1000, block = b)
  }
}
map <- rbindlist(map)
# Two alleles per SNP; block 2 SNP 1 is A/T (strand-ambiguous)
alle <- data.table(id = map$id, a = "G", b = "A")
alle[id == "rs201", `:=`(a = "T", b = "A")]
to_alleles <- function(g, a, b) ifelse(g == 0, paste(b, b), ifelse(g == 1, paste(a, b), paste(a, a)))
ped <- data.table(fid = paste0("F", 1:n), iid = paste0("I", 1:n), p = 0, m = 0, sex = 1, ph = -9)
for (i in seq_along(map$id)) ped[[map$id[i]]] <- to_alleles(geno[[i]], alle$a[i], alle$b[i])
fwrite(ped, file.path(out, "ref.ped"), sep = " ", col.names = FALSE, quote = FALSE)
fwrite(map[, .(chr, id, cm, pos)], file.path(out, "ref.map"), sep = "\t", col.names = FALSE)
for (chr in unique(map$chr)) {
  system2(plink, c("--file", file.path(out, "ref"), "--chr", chr, "--make-bed",
                   "--out", file.path(out, paste0("ref.chr", chr))), stdout = FALSE)
}

# Summary statistics on the bim alleles (A1 = bim column 5)
bim <- rbindlist(lapply(unique(map$chr), function(c) fread(file.path(out, paste0("ref.chr", c, ".bim")))))
setnames(bim, c("CHR", "SNP", "cm", "POS", "A1", "A2"))
bim <- merge(bim, map[, .(SNP = id, block)], by = "SNP")
G <- do.call(cbind, geno)
lead <- sprintf("rs%d01", 1:4); lead[2] <- "rs202"           # block-2 lead is not the ambiguous SNP
theta <- 0.3; se_exp <- 0.02; se_out <- 0.01
bim[, b_true := {
  r <- cor(G[, SNP], G[, lead[block]])
  # count of the bim A1 allele: in the ped coding the first allele (a) is counted by geno
  sign_a1 <- ifelse(A1 == alle$a[match(SNP, alle$id)], 1, -1)
  0.25 * r * sign_a1
}, by = SNP]
bim[, BETA := b_true + rnorm(.N, 0, se_exp / 4)]
bim[, `:=`(SE = se_exp, P = 2 * pnorm(-abs(BETA / se_exp)))]
bim[, `:=`(CIS = block == 1, LOCI = paste0("locus", block))]
fwrite(bim[, .(SNP, CHR, POS, A1, A2, BETA, SE, P, CIS, LOCI)], file.path(out, "exposures", "PROT_A.txt"), sep = "\t")

outc <- bim[, .(SNP, A1, A2, BETA = theta * b_true + rnorm(.N, 0, se_out / 4), SE = se_out)]
flipped <- c("rs102", "rs305", "rs410")                      # reported on the other allele
outc[SNP %in% flipped, `:=`(A1 = A2, A2 = A1, BETA = -BETA)]
outc[SNP == "rs203", `:=`(A1 = "G", A2 = "T")]               # G/T vs G/A: matches on neither strand
fwrite(outc, file.path(out, "outcome.txt"), sep = "\t")

writeLines(sprintf('BUILD: synthetic
SOFTWARE:
  plink: %2$s
REFERENCE_PANEL:
  bfile_template: %1$s/ref.chr{chrom}
OUTCOME:
  name: SYN_OUTCOME
  file: %1$s/outcome.txt
  columns: {SNP: SNP, A1: A1, A2: A2, BETA: BETA, SE: SE}
EXPOSURES:
  name: SYN_PQTL
  dir: %1$s/exposures
  file_pattern: "\\\\.txt$"
  columns: {SNP: SNP, CHR: CHR, A1: A1, A2: A2, BETA: BETA, SE: SE, P: P, CIS: CIS, LOCI: LOCI}
INSTRUMENTS:
  sets: [Cis, Trans, CisTrans]
  p_threshold: 5.0e-8
  clump_r2: 0.001
  clump_kb: 10000
SENSITIVITY:
  min_snps_for_sensitivity: 3
  weighted_median: true
  mr_egger: true
OUTPUT:
  dir: %1$s/results
', out, normalizePath(plink)), file.path(out, "test_config.yaml"))
message("Synthetic MR inputs in ", out, " (true causal effect = ", theta, ")")
