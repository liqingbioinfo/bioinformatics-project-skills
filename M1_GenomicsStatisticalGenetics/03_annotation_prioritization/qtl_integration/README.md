# Molecular-QTL integration: colocalization, SMR and Mendelian randomization

**Purpose.** Test whether a GWAS signal and a molecular QTL (expression, splicing, methylation or protein) point to the same variant and molecular trait. That links a locus to a gene through more than proximity.

The QTL summary statistics come from [M2 · QTLs](../../../M2_BulkTranscriptomics/QTLs/) (tensorQTL) or from public resources such as GTEx, deCODE and UKB-PPP.

## Shared prerequisites and checkpoints

1. **Same build and variant IDs** for the GWAS, the QTL table and the LD reference. Lift over or map IDs first ([Part 2](../../02_gwas_statistical_genetics/genotype_qc_imputation/)).
2. **Allele alignment.** Align the effect allele of each dataset, flip betas where alleles are swapped, and **drop strand-ambiguous A/T and C/G SNPs**. The coloc support function reports how many were removed.
3. **Enough overlap.** The coloc workflow skips a trait that has fewer than 50 harmonized SNPs. The skip is recorded, not hidden.
4. **Matched ancestry.** The QTL panel, the GWAS and any LD reference should be from the same ancestry.

## Methods and their limits

| Method | Question answered | Key assumptions and limits |
| --- | --- | --- |
| **coloc** (`coloc.abf`) | Do the two traits share one causal variant in the region (PP.H4), or do they have distinct ones (PP.H3)? | One causal variant per trait in the region. Results depend on the priors (p1, p2, p12) and on SNP density. coloc.abf uses squared z-scores, so it **ignores the direction of effect**. A high H4 doesn't establish causality. With several independent signals, consider SuSiE-based coloc. |
| **SMR + HEIDI** | Is the GWAS association consistent with acting through the QTL trait at the top cis-QTL? Does HEIDI reject a linkage-only explanation? | Uses only the top cis variant as the instrument. Can't separate causality from pleiotropy. HEIDI needs an LD reference that matches the GWAS and enough variants. A non-significant HEIDI means "not rejected", not "proven". |
| **Mendelian randomization** | What is the causal effect of the molecular trait on the outcome? | Relevance (checked with F statistics), independence and exclusion restriction. With few cis instruments the IVW estimate is close to a Wald ratio, and Egger and weighted median have little power. |

## Contents

| Folder | Status | Provenance |
| --- | --- | --- |
| [`coloc_xqtl/`](coloc_xqtl/) | **Config-driven.** Tested end-to-end on synthetic data. `Archive/` keeps earlier study-specific versions | Qing Li |
| [`coloc_pqtl/`](coloc_pqtl/) | Study-specific scripts (see the table below) | Mixed |
| [`smr/`](smr/) | Pointer to the SMR/HEIDI scripts kept in M6 | Qing Li (M6) |
| [`../../04_mendelian_randomization/`](../../04_mendelian_randomization/) (Part 4) | **Config-driven** `run_mr.R`, tested on simulated data. `External_Original/` keeps the third-party source | `run_mr.R`: Qing Li. Originals: external |

### `coloc_pqtl/`

| Script | What it does | Provenance |
| --- | --- | --- |
| `coloc_pQTLs_eQTLs_GWAS.R` | Runs coloc between pQTLs at cancer GWAS index variants and five cancer GWASs. Supplies the case fraction `s` per cancer | Qing Li. Study-specific inputs |
| `coloc_GWAS_signals.R` | Runs coloc between UKB-PPP pQTLs and mammographic-density GWAS | Co-developed (Guo lab) |
| `coloc-disease.sh` | Reproduces a published pQTL–disease coloc table | Adapted from the code availability of a Nature Immunology paper (DOI 10.1038/s41590-023-01588-w, cited in the script) |

### Mendelian randomization (now Part 4: `04_mendelian_randomization/`)

[`run_mr.R`](../../04_mendelian_randomization/run_mr.R) is a config-driven two-sample MR workflow (Qing Li, 2026-12) based on the adapted external pipeline. It covers:
- reference-allele alignment
- removal of ambiguous and mismatched SNPs
- P < 5×10⁻⁸ instruments, clumped at r² < 0.001 within 10 Mb
- Wald ratio or IVW estimates
- instrument F statistics, Cochran's Q, and (with 3 or more instruments) weighted median and MR-Egger

It was tested on simulated data with PLINK 1.9. The third-party originals are kept in `External_Original/`. See [`04_mendelian_randomization/README.md`](../../04_mendelian_randomization/README.md).
