# Molecular-QTL integration: colocalization, SMR and Mendelian randomization

**Purpose.** Test whether a GWAS signal and a molecular QTL (expression, splicing, methylation or protein) point to the same variant and molecular trait. That links a locus to a gene through more than proximity.

The QTL summary statistics come from [M2 · QTLs](../../../M2_BulkTranscriptomics/02_quantitative_trait_loci/) (tensorQTL) or from public resources such as GTEx, deCODE and UKB-PPP.

## Environment

This folder has its own R environment: [`renv.lock`](renv.lock) (R 4.5.0; coloc, susieR, arrow, data.table, yaml and their dependencies). Run `renv::restore()` from this folder to recreate it. See the [M1 README](../../README.md#analysis-environments-one-per-project) for the per-project convention.

## Shared prerequisites and checkpoints

1. **Same build and variant IDs** for the GWAS, the QTL table and the LD reference. Lift over or map IDs first ([Part 2](../../02_gwas_statistical_genetics/genotype_qc_imputation/)).
2. **Allele alignment.** Align the effect allele of each dataset, flip betas where alleles are swapped, and **drop strand-ambiguous A/T and C/G SNPs**. `GWAS_leadvar_coloc_SMR` writes a harmonization QC table per SMR task and records SNP counts for each coloc test.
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
| [`GWAS_leadvar_coloc_SMR/`](GWAS_leadvar_coloc_SMR/) | **Latest coloc + SMR/HEIDI workflow. Config-driven** ([`config/leadvar_coloc_smr.example.yaml`](config/leadvar_coloc_smr.example.yaml)). GWAS lead variants → cis and trans associations with expression/protein, APA or splicing → coloc and SMR/HEIDI → one table with support flags. Expr path tested end-to-end on synthetic data (SMR and PLINK2 replaced by stand-ins); the original project configs are in [`config/examples/`](config/examples/) | Qing Li (Guo lab project; generalized 2026-12) |
| [`../../04_mendelian_randomization/`](../../04_mendelian_randomization/) (Part 4) | **Config-driven** `run_mr.R`, tested on simulated data. `External_Original/` keeps the third-party source | `run_mr.R`: Qing Li. Originals: external |

### Earlier pQTL SMR scripts (kept in M6)

The SMR/HEIDI scripts of the protein–cancer project stay in [`M6_TherapeuticTargetsDrugs_EHR/IPTW_EHR_local/lead_variants_proteins/`](../../../M6_TherapeuticTargetsDrugs_EHR/IPTW_EHR_local/lead_variants_proteins/) (`5.*` steps: BESD conversion, GWAS × pQTL SMR with `--target-snp`, pQTL × eQTL SMR, result notebooks). They use SMR 1.3.1 with absolute paths from that project and are not config-driven. For new work use `GWAS_leadvar_coloc_SMR/`.

**Checks before reading any SMR result**
- Report `p_HEIDI` with `p_SMR`. A non-rejected HEIDI is consistent with one shared variant; it does not prove one.
- The LD reference must match the GWAS ancestry, build, variant IDs and alleles. Check the SMR log for variants matched and removed.
- State whether the instrument was the top cis-QTL or a chosen `--target-snp`.
- Correct for the number of SMR tests actually run, and report that number.

### Mendelian randomization (now Part 4: `04_mendelian_randomization/`)

[`run_mr.R`](../../04_mendelian_randomization/run_mr.R) is a config-driven two-sample MR workflow (Qing Li, 2026-12) based on the adapted external pipeline. It covers:
- reference-allele alignment
- removal of ambiguous and mismatched SNPs
- P < 5×10⁻⁸ instruments, clumped at r² < 0.001 within 10 Mb
- Wald ratio or IVW estimates
- instrument F statistics, Cochran's Q, and (with 3 or more instruments) weighted median and MR-Egger

It was tested on simulated data with PLINK 1.9. The third-party originals are kept in `External_Original/`. See [`04_mendelian_randomization/README.md`](../../04_mendelian_randomization/README.md).
