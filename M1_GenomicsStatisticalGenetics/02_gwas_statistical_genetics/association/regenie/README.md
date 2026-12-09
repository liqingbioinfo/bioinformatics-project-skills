# Case-control GWAS of large WGS cohorts with REGENIE

**Purpose.** Run genome-wide association for binary traits (0 = control, 1 = case) in large whole-genome-sequencing cohorts with relatedness and population structure. REGENIE handles them in two steps:
- **Step 1** fits a whole-genome ridge regression on a pruned common-SNP set. It produces leave-one-chromosome-out (LOCO) polygenic predictions.
- **Step 2** tests each variant with those predictions as an offset, using Firth logistic regression to control type-I error under case-control imbalance.

**Provenance:** Qing Li (2026-12). Configuration-driven version of her REGENIE protocol notes (QC thresholds, pruning, variant budget, step-1 and step-2 commands, covariates). Option names were checked against the REGENIE v4.1 source.

**Status:**
- **Checked:** `bash -n`; a dry run with stub `plink2`/`regenie` binaries confirmed the generated commands, the input checks (bad phenotype codes and an over-budget step-1 set both stop the run) and the summary step.
- **Not run:** REGENIE itself on real or simulated genotypes.

## Steps and checkpoints

| Step | What happens | Checkpoint |
| --- | --- | --- |
| `check` | Phenotype and covariate files: header `FID IID …`, trait values only 0/1/NA, covariates present | Prints cases, controls and missing per trait. Stops below `min_cases` |
| `step1_variants` | Per chromosome: `--maf 0.01 --mac 100 --geno 0.1 --hwe 1e-15 --snps-only just-acgt --not-chr 23-27 --max-alleles 2`, then `--indep-pairwise 1000 100 0.5`, then merge | Stops if more than `max_variants` (1M) remain. Notes: aim for about 500K–1M independent common variants |
| `step1` | `regenie --step 1 --bt --bsize 100 --lowmem` with phenotype and covariates | Writes `*_pred.list` and per-trait `.loco` files |
| `step2_variants` | Per chromosome: `--geno 0.05 --maf 0.01` (lower the MAF to keep rare variants) | — |
| `step2` | `regenie --step 2 --bt --firth --approx --pThresh 0.01 --bsize 200 --pred …_pred.list --af-cc --gz`, one job per chromosome | `EXTRA` column flags tests that failed (`TEST_FAIL`) |
| `summary` | Merge chromosomes per trait; add P = 10^−LOG10P; λGC; hits with P < 5×10⁻⁸ | Check λGC (inflation) and the count of flagged tests before reading hits |

## Configuration and run

Config: [`config/regenie_gwas.example.yaml`](config/regenie_gwas.example.yaml), **one config per ancestry group**. It holds:
- genotype `pgen` template (`chr{chrom}`) and analysis-sample list
- phenotype and covariate files, columns and categorical covariates
- step-1 QC and pruning thresholds, plus the variant budget
- step-1 and step-2 block sizes and Firth options
- output directory

```bash
bash run_regenie_gwas.sh config/my_regenie.yaml                        # all steps
bash run_regenie_gwas.sh config/my_regenie.yaml step2 summary          # rerun from step 2
sbatch --cpus-per-task=16 --mem=64G --time=3-00:00:00 run_regenie_gwas.sh config/my_regenie.yaml
```

**Inputs**
- **WGS genotypes:** PLINK2 `pgen` per chromosome, after sample QC (call rate, sex check, relatedness, ancestry assignment).
- **Phenotype file:** `FID IID <trait>`, coded 0/1/NA.
- **Covariate file:** `FID IID Sex Age PC1 … PC5`. Per the notes, use Age + PC1–5, and add Sex when both sexes are present.

**Outputs** in `OUTPUT.dir`:
- `step1/<prefix>_step1_pred.list` and `.loco` files
- `step2/<prefix>_chr<N>_<trait>.regenie.gz`, with columns `CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ [A1FREQ_CASES A1FREQ_CONTROLS] N [N_CASES N_CONTROLS] TEST BETA SE CHISQ LOG10P EXTRA`
- `<prefix>_<trait>.regenie.tsv.gz`, `.summary.tsv` and `.top_hits.tsv`
- logs in `logs/`

**Dependencies:** PLINK 2.0, REGENIE (v4.x), Python 3 with PyYAML, xargs.

## Choices and caveats

- **Effect allele.** `BETA` is the log-odds per copy of **ALLELE1** (the ALT allele in the pgen). Carry this into meta-analysis and MR harmonization.
- **Ancestry.** Run each ancestry group separately with its own PCs and pruning, then meta-analyse. The notes suggest pruning r² ≈ 0.45 for EUR (about 982K variants) and 0.2 for AFR (about 948K) in a cohort of AGD250K size.
- **Firth.** Firth (with `--approx` for speed) is applied only to tests with P below `pThresh` (0.01 here; REGENIE's default is 0.05). Very rare variants and very unbalanced traits still give unstable estimates, so raise `min_mac` for small case counts.
- **Relatedness.** Step 1 accounts for relatedness and structure through the LOCO predictions. Close relatives can still be removed with `keep_samples` if required by the study design.
- **Step-1 SNPs.** Use only well-genotyped common variants. Don't add rare variants to step 1. REGENIE refuses more than 1M variants without `--force-step1`, which the script doesn't set.
- **Next steps.** Lead-variant selection: [`../../ld_clumping/`](../../ld_clumping/). Meta-analysis across ancestries or cohorts: [`../../meta_analysis/`](../../meta_analysis/).
