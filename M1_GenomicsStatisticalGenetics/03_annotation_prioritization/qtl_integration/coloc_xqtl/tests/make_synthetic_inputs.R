#!/usr/bin/env Rscript
# Builds a small synthetic GWAS + eQTL dataset to smoke-test coloc_gwas_xqtl.R.
# These data are simulated: they say nothing about any real cohort.
#
# Usage: Rscript tests/make_synthetic_inputs.R <output_dir>
# Then:  Rscript coloc_gwas_xqtl.R --config <output_dir>/test_config.yaml --dataset SYN
#
# Design (chromosome 1, 200 variants):
#   PHENO_SHARED   QTL and GWAS share causal variant rs100       -> expect PP.H4 high
#   PHENO_DISTINCT GWAS causal rs100, QTL causal rs150 (low LD)  -> expect PP.H3 high
#   PHENO_SPARSE   only 30 variants tested                       -> expect skip (< 50 SNPs)
# Harmonization cases: rs1-rs20 reported on the opposite allele in the GWAS (flip),
# rs21-rs25 strand-ambiguous A/T (removed), rs26-rs28 allele mismatch (removed).
suppressMessages(library(data.table))
set.seed(20261209)
out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) stop("Usage: Rscript make_synthetic_inputs.R <output_dir>")
dir.create(file.path(out, "qtl", "CELL1"), recursive = TRUE, showWarnings = FALSE)

n_snp <- 200
snp <- paste0("rs", seq_len(n_snp))
ref <- rep("C", n_snp); alt <- rep("T", n_snp)
ref[21:25] <- "A"; alt[21:25] <- "T"                     # strand-ambiguous
pvar <- data.table(`#CHROM` = 1, POS = seq(10000, by = 1000, length.out = n_snp),
                   ID = snp, REF = ref, ALT = alt)
fwrite(pvar, file.path(out, "chr1.pvar"), sep = "\t")

frq <- runif(n_snp, 0.1, 0.5)                             # frequency of ALT
# z-scores with a single causal variant and independent variants (no LD), for simplicity
z_signal <- function(causal, strength) { z <- rnorm(n_snp); z[causal] <- strength; z }
gwas_n <- 50000; qtl_n <- 400
se_from <- function(n, f) 1 / sqrt(2 * f * (1 - f) * n)

se_g <- se_from(gwas_n, frq)
z_g <- z_signal(100, 9)
gwas <- data.table(SNP = snp, A1 = alt, A2 = ref, BETA = z_g * se_g, SE = se_g,
                   P = 2 * pnorm(-abs(z_g)), FRQ = frq)
flip <- 1:20                                              # GWAS reports the other allele
gwas[flip, `:=`(A1 = ref[flip], A2 = alt[flip], BETA = -BETA, FRQ = 1 - FRQ)]
gwas[26:28, `:=`(A1 = "G", A2 = "T")]                     # alleles that match on neither strand
gwas <- cbind(V1 = seq_len(nrow(gwas)), gwas)             # mimic the index column the original dropped
fwrite(gwas, file.path(out, "gwas_chr1.tsv"), sep = "\t")

qtl_rows <- function(pheno, causal, keep = seq_len(n_snp)) {
  se_x <- se_from(qtl_n, frq)
  z_x <- z_signal(causal, 9)
  data.table(phenotype_id = pheno, variant_id = snp, af = frq,
             slope = z_x * se_x, slope_se = se_x, pval_nominal = 2 * pnorm(-abs(z_x)))[keep]
}
qtl <- rbind(qtl_rows("PHENO_SHARED", 100),
             qtl_rows("PHENO_DISTINCT", 150),
             qtl_rows("PHENO_SPARSE", 100, keep = 101:130))
fwrite(qtl, file.path(out, "qtl", "CELL1", "SYN.cis_qtl_pairs.1.tsv"), sep = "\t")

cfg <- sprintf('BUILD: synthetic
CHROMS: [1]
GWAS:
  file_template: %1$s/gwas_chr{chrom}.tsv
  drop_first_column: true
  type: cc
  sample_size: %2$d
  columns: {SNP: SNP, A1: A1, A2: A2, BETA: BETA, SE: SE, P: P, FRQ: FRQ}
QTL_DATASETS:
  SYN:
    qtl_type: eQTL
    sample_size: %3$d
    cells: [CELL1, CELL_WITHOUT_FILES]
    qtl_template: %1$s/qtl/{cell}/SYN.cis_qtl_pairs.{chrom}.tsv
    pvar_template: %1$s/chr{chrom}.pvar
COLOC:
  min_overlap_snps: 50
  pp_h4_details_threshold: 0.5
  p1: 1.0e-4
  p2: 1.0e-4
  p12: 1.0e-5
  flank_label_bp: 500000
OUTPUT:
  root: %1$s/results
', normalizePath(out), gwas_n, qtl_n)
writeLines(cfg, file.path(out, "test_config.yaml"))
message("Synthetic inputs written to ", normalizePath(out))
