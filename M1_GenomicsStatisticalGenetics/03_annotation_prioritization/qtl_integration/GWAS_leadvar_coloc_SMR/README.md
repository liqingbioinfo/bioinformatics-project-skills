# GWAS lead variants → molecular QTLs → coloc + SMR/HEIDI

**Purpose.** Start from the lead variants of a GWAS and ask which molecular features (gene expression or protein abundance, alternative polyadenylation, splicing) they are associated with, in *cis* and in *trans*. Then test each significant association with two independent lines of evidence: colocalization (`coloc.abf`) and SMR + HEIDI. The output is one table per analysis that flags which lead-variant → feature links are supported.

This is the latest version of the coloc and SMR/HEIDI code used in one of our projects. It was then generalized so that one YAML file describes a new project. It replaces the earlier `coloc_xqtl/`, `coloc_pqtl/` and `smr/` folders (removed 2026-12; still in git history).

## Workflow

| Step | Script | What it does | Main output |
| --- | --- | --- | --- |
| 01 | `01_LeadVariants_Profile_lm_complete.R` | For each GWAS cohort, regresses every feature on the dosage of every lead variant (`lm`, QTL-cohort genotypes). Features within `lm_flank_bp` of the lead variant are labelled *cis*, all others *trans* | `<Analysis>_<cohort>_leadvar_*_lm.csv` |
| 01b | `01b_LeadVariants_BF_significant.R` | Applies Bonferroni separately per GWAS cohort × cis/trans (α = `bf_alpha` / number of tests) | `lm_cis`, `lm_trans` tables |
| 01c | `01c_LeadVariants_BF_significant_tensorqtls.R` | Pulls the significant features out of the full phenotype BED as a plain table for tensorQTL | `tensorqtl_pheno_subset` |
| 02 | `02_run_tensorqtl_regions.sh` | Restricts genotypes to the lead-variant regions (`plink2 --extract bed1`) and runs `tensorqtl --mode trans --pval_threshold 1`. This writes dense regional statistics, which coloc and HEIDI need | `qtl_source` (`.trans_qtl_pairs.parquet` or `.txt.gz`) |
| 03 | `coloc.R` | Runs `coloc.abf` for each significant association, on the region lead ± `lm_flank_bp`, after allele harmonization | `coloc_res.cis`, `coloc_res.trans` |
| 04 | `GWAS_leadvar_run_SMR_HEIDI.sh` (calls `GWAS_leadvar_SMR_HEIDI_inputs.R` → `smr_expr.R`) | Writes the SMR inputs (`.ma`, `.esd`, `.flist`, harmonization QC), builds a BESD file and a task-specific LD panel, then runs SMR with `--target-snp` (the top harmonized QTL SNP) | `SMR_res.cis_trans` plus a manifest and run-status table |
| 05 | `01d_LeadVariants_BF_significant_coloc_smrheidi.R` | Joins the lm, coloc and SMR results and adds support flags | `<Analysis>_<cohorts>_cis_trans_BFsig.coloc_smrheidi.csv` and `.summary.csv` |

Run the steps from the `qtl_integration/` folder:

```sh
CFG=config/my_project.yaml   # copied from config/leadvar_coloc_smr.example.yaml
A=Expr                       # Expr | APA | Splice
Rscript GWAS_leadvar_coloc_SMR/01_LeadVariants_Profile_lm_complete.R       --config $CFG --analysis $A --cohort ALL
Rscript GWAS_leadvar_coloc_SMR/01b_LeadVariants_BF_significant.R           --config $CFG --analysis $A --cohort ALL
Rscript GWAS_leadvar_coloc_SMR/01c_LeadVariants_BF_significant_tensorqtls.R --config $CFG --analysis $A
bash    GWAS_leadvar_coloc_SMR/02_run_tensorqtl_regions.sh                 --config $CFG --analysis $A
Rscript GWAS_leadvar_coloc_SMR/coloc.R                                     --config $CFG --analysis $A
bash    GWAS_leadvar_coloc_SMR/GWAS_leadvar_run_SMR_HEIDI.sh               --config $CFG --analysis $A
Rscript GWAS_leadvar_coloc_SMR/01d_LeadVariants_BF_significant_coloc_smrheidi.R --config $CFG --analysis $A
```

`--cohort ALL` runs every cohort listed in `GWAS_COHORTS`. Step 05 also accepts `--dry-run`, which checks inputs and headers without writing anything.

## Configuration

Copy [`../config/leadvar_coloc_smr.example.yaml`](../config/leadvar_coloc_smr.example.yaml). Each key is commented there. In short:

- **Top level:** `BUILD`, `CHROMS`, `gene_annot_file` (GTF), and `SOFTWARE` (`plink2`, `smr`, `python`).
- **`GWAS_COHORTS`:** one entry per GWAS. Each entry gives the lead-variant table, the per-chromosome summary statistics (`dir` + `pattern`), the sample sizes and the ancestry-matched LD reference used for SMR/HEIDI (`ld_reference`, with a `{chrom}` template).
  - `type: cc` needs `N_case`, `N_control` and `N_total`. coloc then receives `N = N_total` and `s = N_case / N_total`.
  - `type: quant` needs `N_total` and, optionally, `sdY` (default 1).
- **`QTL_ANALYSES.<Expr|APA|Splice>`:** the phenotype file, the `.traw` genotype template, `lm_flank_bp`, the Bonferroni settings, the tensorQTL inputs and outputs, the `coloc` priors and `qtl_sdY`, the `smr` options and the file names passed between steps.

[`leadvar_config.R`](leadvar_config.R) translates this generic layout into the key names the scripts used in the original project (`ASSOCIATION_DEFAULTS.gwas`, `<Analysis>_QTLs`, `smr_ld_<cohort>`). It never overwrites a key that is already set, so the original project configs still run unchanged. They are kept in [`../config/examples/`](../config/examples/) as worked examples. Their cluster paths were replaced by `/path/to/...` placeholders (2026-12); the rest of each path shows the original layout.

## Inputs and their formats

| Input | Format |
| --- | --- |
| Lead variants | Table with an rsID column (`rsID` or `RSID`) and either `CHR` + `BP` or an `ID` of the form chr:pos:ref:alt |
| GWAS summary statistics | One file per chromosome with columns `RSID`, `A1` (effect allele), `A2`, `BETA`, `SE`, `P`, plus `SNP_CHR_POS`, `POS` or `BP`. Optional `FRQ` (frequency of A1) and `N` |
| Phenotypes | **Expr:** CSV with features in rows and samples in columns, covariate-adjusted. **APA/Splice:** tensorQTL BED |
| QTL-cohort genotypes | PLINK2 `.traw` per chromosome (step 01) and a PLINK2 pfile of the autosomes (step 02) |
| QTL source | tensorQTL `.trans_qtl_pairs` output (parquet or text) with columns `phenotype_id`, `variant_id`, `b`/`slope`, `b_se`/`slope_se`, `pval`/`pval_nominal`, `af` |
| LD reference | PLINK bed/bim/fam per chromosome, ancestry-matched to each GWAS cohort |

## Support rule (step 05)

An association is flagged `support_coloc0p8_or_SMR = TRUE` when at least one of the following holds:
- **coloc:** PP.H4 > `support_pp4_min` (default 0.8)
- **SMR:** p_SMR < `support_smr_alpha` / *n*, where *n* is the number of SMR tests actually performed, **and** p_HEIDI > `support_heidi_min` (default 0.05)

All three thresholds can be changed in the analysis block or through environment variables (`CS_PP4_MIN`, `CS_SMR_ALPHA`, `CS_HEIDI_MIN`). The summary file records the thresholds used.

## Dependencies

- **R:** `data.table`, `yaml`, `coloc` (step 03), and `R.utils` for gzipped text. `arrow` is needed only when the QTL source is parquet. Set `tensorqtl.output_text: true` to avoid it.
- **Software:** PLINK2 (steps 02 and 04), SMR ≥ 1.3 with `--target-snp` (step 04), and Python with tensorQTL (step 02).

## Interpretation and limits

- **Trans tests are many and the QTL cohort is small.** Bonferroni within cohort × cis/trans controls false positives in step 01b but not the power problem. A trans hit without coloc or SMR support is weak evidence.
- **The regions are centred on the GWAS lead variant, also for trans features.** SMR places the probe at the lead position and sets `--cis-wind` to `ceiling(lm_flank_bp / 1000)` kb, so that the region tested is the GWAS locus, not the feature's own cis window.
- **coloc.abf assumes one causal variant per trait** in the region and ignores the direction of effect. A locus with several independent signals needs a SuSiE-based coloc.
- **HEIDI p > 0.05 means "not rejected", not "proven".** It is only as good as the LD reference match. SNPs absent from the LD panel cannot be instruments or HEIDI SNPs.
- **Dense regional statistics are required.** Step 02 keeps cis pairs because tensorQTL trans mode removes pairs within ±5 Mb only when the phenotype file is a BED with positions; the step 01c subset has no positions (checked in the tensorQTL 1.0.10 source). If a region has no QTL rows, coloc reports `no_qtl_variant_in_window` or `too_few_overlap_snps` instead of a result.
- **`qtl_sdY` must match the phenotype scale.** 1.0 is right for inverse-normalized or standardized phenotypes.

More technical detail on coloc and SMR input preparation (ID formats, harmonization and frequency handling) is in [`README.coloc.md`](README.coloc.md).

## Validation status

| Check | Result |
| --- | --- |
| Synthetic end-to-end test of the Expr path: [`tests/run_synthetic_test.sh`](tests/run_synthetic_test.sh) | **Passes.** One simulated cis and one trans association reach Bonferroni significance and colocalize (PP.H4 > 0.99). SMR and PLINK2 are replaced by small stand-ins, so this checks the wiring and file formats, not SMR statistics |
| Sample-size handling (`test_coloc_sample_sizes.R`) | Passes for the generic `cc` and `quant` forms and for the original project config |
| Step 02 (`02_run_tensorqtl_regions.sh`) | Commands checked with stand-in executables only. tensorQTL and PLINK2 were not run here |
| APA and Splice analyses | Not tested on synthetic data in this repository |
| Real data | The scripts were used for one project with the original configs. No results are included here |

Run the synthetic test with `bash tests/run_synthetic_test.sh /path/to/plink1.9 [work_dir]`. PLINK 1.9 builds the simulated LD panel.

## Provenance

Qing (Leah) Li, written for one project in Dr. Xingyi Guo's lab. Generalized in 2026-12: generic YAML layout, `leadvar_config.R`, step 02 wrapper, quantitative-trait GWAS support in coloc, optional `arrow`, and the synthetic test. The statistical methods are coloc (Giambartolomei et al. 2014) and SMR/HEIDI (Zhu et al. 2016).
