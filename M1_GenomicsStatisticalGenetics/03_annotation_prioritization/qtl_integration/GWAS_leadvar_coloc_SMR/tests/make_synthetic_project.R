#!/usr/bin/env Rscript
# Simulated mini-project to smoke-test the generic GWAS_leadvar_coloc_SMR workflow
# (steps 01, 01b, 01c, 03 coloc, 04 SMR input preparation, 05 combine).
# Nothing here describes real data.
#
# Usage: Rscript tests/make_synthetic_project.R <output_dir> [plink1.9 binary]
# Normally called by tests/run_synthetic_test.sh.
#
# Design: 200 samples; two GWAS lead variants (rs100 chr1:1,000,000; rs200 chr2:2,000,000).
#   GENE_A (chr1, 40 kb from rs100)  expression ~ rs100      -> cis signal, shared with GWAS
#   GENE_B (chr2, far from rs100)    expression ~ rs100      -> trans signal, shared with GWAS
#   GENE_C, GENE_D                   null
# The QTL source (tensorQTL-style text) and GWAS share the causal variant rs100, so coloc
# should give PP.H4 ~ 1 for both GENE_A (cis) and GENE_B (trans).
suppressMessages(library(data.table))
set.seed(7)
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]; plink <- if (length(a) >= 2) a[2] else NA
if (is.na(out)) stop("Usage: Rscript make_synthetic_project.R <output_dir> [plink1.9]")
for (d in c("geno", "gwas", "pheno", "qtl", "ld", "results")) dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)

n <- 200; ids <- paste0("S", seq_len(n))
g100 <- rbinom(n, 2, 0.4); g200 <- rbinom(n, 2, 0.3)

# ---- genotypes (.traw, PLINK2 A-transpose layout; IDs rsID;chr_pos_REF_ALT; FID_IID samples)
write_traw <- function(chrom, snps, pos, G) {
    dt <- data.table(CHR = chrom, SNP = paste0(snps, ";chr", chrom, "_", format(pos, scientific = FALSE, trim = TRUE), "_A_G"),
                     `(C)M` = 0, POS = pos, COUNTED = "G", ALT = "A")
    gm <- as.data.table(G); setnames(gm, paste0(ids, "_", ids))
    fwrite(cbind(dt, gm), file.path(out, "geno", sprintf("cohort.chr%d.traw", chrom)), sep = "\t")
}
write_traw(1, c("rs100", "rs101"), c(1000000, 1200000), rbind(g100, rbinom(n, 2, 0.2)))
write_traw(2, c("rs200", "rs201"), c(2000000, 2300000), rbind(g200, rbinom(n, 2, 0.2)))

# ---- phenotypes: residual CSV (gene symbol x samples) and tensorQTL BED (Ensembl IDs)
z <- function(x) as.numeric(scale(x))
expr <- rbind(GENE_A = z(0.9 * g100 + rnorm(n)), GENE_B = z(0.6 * g100 + rnorm(n)),
              GENE_C = z(rnorm(n)), GENE_D = z(rnorm(n)))
csv <- data.table(gene = rownames(expr), expr); setnames(csv, c("gene", ids))
fwrite(csv, file.path(out, "pheno", "expression_residuals.csv"))
genes <- data.table(chr = c(1, 2, 2, 1), start = c(1040000, 50000000, 2010000, 90000000),
                    end = c(1060000, 50020000, 2030000, 90020000), sym = rownames(expr),
                    ens = sprintf("ENSG%011d.1", 1:4))
bed <- data.table(`#chr` = paste0("chr", genes$chr), start = genes$start - 1, end = genes$start,
                  gene_id = genes$ens, expr)
setnames(bed, c("#chr", "start", "end", "gene_id", ids))
fwrite(bed, file.path(out, "pheno", "expression.tensorqtl.bed"), sep = "\t")
system2("gzip", c("-f", file.path(out, "pheno", "expression.tensorqtl.bed")))
gtf <- genes[, sprintf('chr%d\tSYN\tgene\t%d\t%d\t.\t+\t.\tgene_id "%s"; gene_type "protein_coding"; gene_name "%s";',
                      chr, start, end, ens, sym)]
writeLines(c("##description: synthetic", gtf), file.path(out, "genes.gtf"))

# ---- GWAS lead variants (rsID column must be named rsID for step 05) and per-chr summary stats
fwrite(data.table(rsID = c("rs100", "rs200"), CHR = c(1, 2), BP = c(1000000, 2000000), P_GWAS = c(1e-12, 1e-9)),
       file.path(out, "gwas", "EUR_lead_variants.txt"), sep = "\t")
region_snps <- function(chrom, lead_bp, lead_id, n_snp = 150) {
    pos <- sort(unique(c(lead_bp, lead_bp + sample(-400000:400000, n_snp))))
    data.table(CHR = chrom, POS = pos, RSID = ifelse(pos == lead_bp, lead_id, paste0("rs", chrom, pos)))
}
r1 <- region_snps(1, 1000000, "rs100"); r2 <- region_snps(2, 2000000, "rs200")
make_gwas <- function(r, causal, zc) {
    zz <- rnorm(nrow(r)); zz[r$RSID == causal] <- zc
    se <- 0.01
    data.table(RSID = r$RSID, A1 = "G", A2 = "A", BETA = zz * se, SE = se, P = 2 * pnorm(-abs(zz)),
               POS = r$POS, FRQ = 0.35, N = 100000)
}
fwrite(make_gwas(r1, "rs100", 9), file.path(out, "gwas", "EUR.chr1.tsv"), sep = "\t")
fwrite(make_gwas(r2, "rs200", 7), file.path(out, "gwas", "EUR.chr2.tsv"), sep = "\t")

# ---- QTL source (tensorQTL trans output, text): GENE_A and GENE_B regional stats around rs100
qtl_rows <- function(pheno, zc) {
    zz <- rnorm(nrow(r1)); zz[r1$RSID == "rs100"] <- zc
    data.table(phenotype_id = pheno, variant_id = paste0(r1$RSID, ";chr1_", format(r1$POS, scientific = FALSE, trim = TRUE), "_A_G"),
               b = zz * 0.05, b_se = 0.05, pval = 2 * pnorm(-abs(zz)), af = 0.35)
}
q <- rbind(qtl_rows("GENE_A", 10), qtl_rows("GENE_B", 8))
fwrite(q, file.path(out, "qtl", "Expr_regions.trans_qtl_pairs.txt.gz"), sep = "\t")

# ---- LD reference for SMR (PLINK bed/bim/fam of the chr1 region), if PLINK 1.9 is given
if (!is.na(plink)) {
    m <- 300
    ped <- data.table(fid = paste0("R", 1:m), iid = paste0("R", 1:m), p = 0, mo = 0, s = 1, ph = -9)
    for (k in seq_len(nrow(r1))) {
        g <- rbinom(m, 2, 0.35)
        ped[[r1$RSID[k]]] <- ifelse(g == 0, "A A", ifelse(g == 1, "G A", "G G"))
    }
    fwrite(ped, file.path(out, "ld", "ref.ped"), sep = " ", col.names = FALSE, quote = FALSE)
    fwrite(r1[, .(CHR, RSID, 0, POS)], file.path(out, "ld", "ref.map"), sep = "\t", col.names = FALSE)
    system2(plink, c("--file", file.path(out, "ld", "ref"), "--make-bed", "--out", file.path(out, "ld", "EUR.chr1")),
            stdout = FALSE)
}

res <- file.path(out, "results")
writeLines(sprintf('PROJECT: synthetic
COHORT: SYN
BUILD: synthetic
CHROMS: [1, 2]
gene_annot_file: %1$s/genes.gtf
SOFTWARE:
  plink2: %1$s/plink2_stub.sh
GWAS_COHORTS:
  - name: EUR
    type: cc
    N_case: 20000
    N_control: 80000
    N_total: 100000
    lead_variants: %1$s/gwas/EUR_lead_variants.txt
    dir: %1$s/gwas
    pattern: "^EUR[.]chr[0-9]+[.]tsv$"
    ld_reference: %1$s/ld/EUR.chr{chrom}
QTL_ANALYSES:
  Expr:
    phenotype_file: %1$s/pheno/expression_residuals.csv
    genotype:
      traw_template: %1$s/geno/cohort.chr{chrom}.traw
      sample_id_mode: auto
      snp_id_separator: ";"
      snp_id_rsid_field: 1
    lm_flank_bp: 500000
    lm_outdir: %2$s
    lm_cis: %2$s/Expr_EUR_cis_BFsig.csv
    lm_trans: %2$s/Expr_EUR_trans_BFsig.csv
    tensorqtl_bed_file: %1$s/pheno/expression.tensorqtl.bed.gz
    tensorqtl_pheno_subset: %2$s/lm_cis_trans.pheno.txt.gz
    qtl_source: %1$s/qtl/Expr_regions
    coloc:
      qtl_sdY: 1.0
      min_overlap_snps: 50
      p1: 1.0e-4
      p2: 1.0e-4
      p12: 1.0e-5
    smr:
      min_overlap_snps: 3
    coloc_res:
      cis: %2$s/coloc/Expr_EUR_cis_BFsig.coloc.csv
      trans: %2$s/coloc/Expr_EUR_trans_BFsig.coloc.csv
    SMR_res:
      cis_trans: %2$s/SMR_HEIDI/SMR_HEIDI.Expr.cis_and_trans.SMR_HEIDI.results.tsv
', out, res), file.path(out, "synthetic_project.yaml"))

# PLINK2 stand-in for the SMR tests: --freq: writes .afreq from the .bim (AF 0.35).
# --make-bed calls (LD subsetting in the SMR runner) are forwarded to PLINK 1.9 when it was given.
writeLines(c('#!/usr/bin/env bash',
  if (!is.na(plink)) sprintf('for a in "$@"; do [[ $a == --make-bed ]] && exec %s "$@"; done', normalizePath(plink)),
  'while [[ $# -gt 0 ]]; do case "$1" in --bfile) b=$2; shift 2;; --out) o=$2; shift 2;; *) shift;; esac; done',
  'b=${b//\\"/}; b=${b//\\x27/}; o=${o//\\x27/}',
  "awk 'BEGIN{OFS=\"\\t\"; print \"#CHROM\",\"ID\",\"REF\",\"ALT\",\"ALT_FREQS\",\"OBS_CT\"} {print $1,$2,$6,$5,0.35,600}' \"$b.bim\" > \"$o.afreq\""),
  file.path(out, "plink2_stub.sh"))
Sys.chmod(file.path(out, "plink2_stub.sh"), "0755")
message("Synthetic project in ", out, "\nConfig: ", file.path(out, "synthetic_project.yaml"))
