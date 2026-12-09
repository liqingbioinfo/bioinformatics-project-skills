# Part 4 · Two-sample Mendelian randomization (`run_mr.R`)

MR follows QTL integration (Part 3): colocalization and SMR suggest which molecular traits share a signal with the disease, and MR estimates their causal effect.

**Purpose.** Estimate the causal effect of a molecular exposure (for example a plasma protein, using pQTLs as instruments) on a disease outcome from GWAS summary statistics. Cis, trans and cis+trans instrument sets are analysed separately, because cis instruments are less prone to pleiotropy.

## Provenance

| Folder or file | What it is |
| --- | --- |
| `External_Original/` | Third-party MR scripts as received (`MR-V1.r`, `MR-V1.decode.r`, `MR-support-V1.r`, `MR-decode.sh`). Kept unchanged. **Original authors to be cited**: the files don't name them |
| `run_mr.R` + `config/` | **Configuration-driven rewrite by Qing Li (2026-12)**. It keeps the method of the original scripts as adapted for the deCODE / UKB-PPP cancer analyses (that adapted copy differed from `External_Original/` only in its file paths and was removed in 2026-12 as redundant), fixes the issues listed below, and adds instrument-strength and sensitivity analyses |

## Steps and checkpoints

1. **Outcome:** read the summary statistics and drop rows missing SNP, alleles, BETA or SE.
2. **Exposure files**, one per molecular trait: split into **Cis**, **Trans** and **CisTrans** sets by the `CIS` column.
3. **Per locus,** intersect exposure, outcome and the reference `.bim`. Then **align both datasets to the reference alleles**:
   - flip betas where alleles are swapped
   - accept strand complements
   - **remove strand-ambiguous A/T and C/G SNPs and SNPs matching on neither strand**
   
   Counts go to `harmonization_qc.tsv`.
4. **Instruments:** keep P < 5×10⁻⁸, then PLINK 1.9 clumping per locus (r² < 0.001 within 10 Mb) against an ancestry-matched 1000G panel.
5. **Estimates:**
   - **1 instrument:** Wald ratio
   - **2 or more:** IVW with Cochran's Q
   - **3 or more:** also **weighted median** and **MR-Egger**, including the Egger intercept
6. **Instrument strength:** mean and minimum F = (β/SE)² per set. F < 10 indicates weak-instrument bias, which pulls estimates toward the confounded association.

## Configuration and run

Config: [`config/mr.example.yaml`](config/mr.example.yaml). It sets:
- the PLINK binary and reference-panel template
- outcome file and columns
- exposure directory, file pattern and columns
- instrument thresholds
- sensitivity options
- output directory

The thresholds are the original analysis values.

```bash
Rscript run_mr.R --config config/my_mr.yaml
sbatch --mem=20G --time=2-00:00:00 --wrap "Rscript run_mr.R --config config/my_mr.yaml"
```

**Inputs:**
- **Exposure files**, one per trait, with columns `SNP, CHR, A1, A2, BETA, SE, P, CIS, LOCI`. `LOCI` is optional; without it, each chromosome counts as one locus.
- **Outcome file** with `SNP, A1, A2, BETA, SE`.
- **Reference panel** per chromosome on the same build and IDs.

BETA always refers to A1. Column names are mapped in the config.

**Outputs** in `OUTPUT.dir`, named `<outcome>_<exposure source>.*`:
- `mr_results.tsv`: exposure, instrument set, method, nsnp, b, se, pval, mean_F, min_F, Q, Q_pval, Egger intercept and its P, instrument IDs
- `instruments.tsv`: per-SNP aligned effects, effect and other allele, F statistic
- `harmonization_qc.tsv`: SNPs in common, ambiguous removed, mismatched removed, flipped (exposure and outcome), harmonized, instruments
- `sessionInfo.txt`

**Dependencies:** R with `yaml`, `data.table` and `TwoSampleMR` (MRCIEU, GitHub); PLINK 1.9.

## Changes from the original scripts

- **Mismatched alleles are removed.** SNPs matching the reference on neither strand were kept unflipped before.
- **Filter, then clump.** The P threshold is applied before clumping instead of after. PLINK clumps greedily from the most significant variant, so the significant index variants are the same, and it runs faster.
- **Empty loci are handled.** A locus with no usable SNPs no longer re-uses the previous locus's instruments (a stale-variable bug).
- **Narrower missing-value filter.** Outcome rows are dropped only for missing values in the columns MR uses, not in any column.
- **Unused dependencies removed:** BEDMatrix, susieR, ddpcr. The commented-out SuSiE and Steiger code remains in `External_Original/MR-V1.decode.r` for reference.

## Validation

[`tests/make_synthetic_inputs.R`](tests/make_synthetic_inputs.R) builds a simulated 500-person reference panel with four independent LD blocks. It adds one cis and three trans pQTL signals with a true causal effect of 0.3. It also builds in 3 allele-flipped outcome SNPs, 1 strand-ambiguous SNP and 1 allele mismatch.

With PLINK 1.9:
- one instrument was selected per block (Cis 1, Trans 3, CisTrans 4)
- harmonization counts matched the design
- estimates recovered the effect: Wald ratio 0.28 (SE 0.04), IVW 0.29–0.30 (SE 0.02), weighted median 0.29–0.30

MR-Egger was uninformative (SE ≈ 0.9) because the simulated instruments have near-equal strength. That's expected: Egger needs variation in instrument strength.

The pipeline has not been re-run on the original deCODE / UKB-PPP cancer data.

```bash
Rscript tests/make_synthetic_inputs.R /tmp/mr_test /path/to/plink1.9
Rscript run_mr.R --config /tmp/mr_test/test_config.yaml
```

## Interpretation limits

- **Assumptions:** instruments affect the exposure (relevance, checked by F), share no confounders with the outcome (independence), and affect the outcome only through the exposure (exclusion restriction). The last two can't be verified from the data.
- **Pleiotropy checks:** the IVW Q statistic and the Egger intercept test for heterogeneity and directional pleiotropy, but both have low power with few instruments. Most cis-pQTL analyses have one to three instruments.
- **Sample overlap:** overlap between the exposure and outcome samples biases estimates toward the observational association, especially with weak instruments.
- **Reporting:** report results with the instrument set, F statistics and the sensitivity estimates, and correct for the number of exposures tested. For SMR and colocalization, see [`../smr/`](../03_annotation_prioritization/qtl_integration/smr/) and [`../coloc_xqtl/`](../03_annotation_prioritization/qtl_integration/coloc_xqtl/).
