# Genotype QC, imputation and harmonization

**Purpose.** Produce analysis-ready genotypes from imputed array data across cohorts: well-imputed, biallelic SNPs; consistent IDs, alleles and build; sample and variant QC; and ancestry PCs for covariates. The output feeds association testing, QTL mapping (M2) and TWAS (M2).

## Run sheet

| Order | File | What it is | Status · provenance |
| --- | --- | --- | --- |
| 0 | [`TopMed_Genotype_Imputation.md`](TopMed_Genotype_Imputation.md) | Flowchart of pre-imputation checks (HRC/1000G `check-bim`, strand and allele fixes, `checkVCF`), TOPMed server imputation, and post-imputation filtering (R² ≥ 0.3, MAF ≥ 0.01) | **Documented procedure** (no runnable commands) · Qing Li |
| 1 | [`run_genotype_qc.sh`](run_genotype_qc.sh) + [`config/genotype_qc.example.yaml`](config/genotype_qc.example.yaml) | **Config-driven** QC: imputation-quality filter → cohort merge → sample subset and dedup → PLINK2 QC → traw export → LD pruning + PCA → missingness | Stub-tested control flow · Qing Li (2026-12) |
| 1 (record) | [`GenotypeProcessCode_202605.sh`](GenotypeProcessCode_202605.sh) | Original commands of the 2026-05 multi-cohort CRC genotype processing that the wrapper reproduces | Record of the original run · Qing Li |
| 2 | [`CHRPOS_to_RS_dbsnp_157.sh`](CHRPOS_to_RS_dbsnp_157.sh) | SLURM array: add dbSNP 157 rsIDs with `bcftools annotate`, then count rsID / no-match / other IDs per chromosome | Study-specific paths · Qing Li |
| 3 | [`Liftover.py`](Liftover.py) | hg19 → hg38 coordinate liftover of VCF records with pyliftover. Logs written and skipped counts | Study-specific paths · Qing Li |
| notes | [`Genotype_vcf_plink_dataflow_202605.md`](Genotype_vcf_plink_dataflow_202605.md) | Annotated data flow for the 2026-05 processing (rsID annotation, liftover, PLINK2 QC, traw, PCA), including a superseded approach | Notes · Qing Li |
| notes | [`PLINK_commands_2024.md`](PLINK_commands_2024.md) | Earlier (2024) vcftools/bcftools filter, VCF → PLINK 1.9, PCA, PLINK2 `--glm` and LDSC examples. Includes an approach marked "Abandon" with the reason | Notes · Qing Li |

## `run_genotype_qc.sh`

**Steps**, each run per chromosome with `parallel_jobs` at a time:
1. **filter:** for each cohort, optionally assign `CHROM:POS:REF:ALT` IDs where missing, then keep SNPs that are biallelic and pass `R2 > min_r2 & MAF > min_maf` (INFO fields), optionally only listed samples.
2. **merge:** `bcftools merge` across cohorts.
3. **subset:** keep the target samples and remove duplicate SNP records (`bcftools norm --rm-dup snps`).
4. **qc:** VCF → pgen with hard calls, then `--snps-only just-acgt --maf --geno --hwe`.
5. **export:** GT and dosage (`DS`) `.traw` with **ALT forced as the counted (effect) allele**, as in the original.
6. **pca:** `--indep-pairwise 200 100 0.1` per chromosome, merge, `--pca`.
7. **missing:** per-sample and per-variant missingness before the call-rate filter.

```bash
bash run_genotype_qc.sh config/my_genotype_qc.yaml                 # all steps
bash run_genotype_qc.sh config/my_genotype_qc.yaml qc export pca   # resume from a step
```

**Inputs:**
- per-cohort imputed VCFs (TOPMed/minimac, with `INFO/R2` and `INFO/MAF`), per chromosome or genome-wide
- optional sample lists

**Outputs** under `OUTPUT.dir`: `01_filtered/` … `07_missing/`:
- QC'd pgen per chromosome (`04_qc/*.qc.*`)
- `05_traw/*.GT.traw` and `*.dosage.traw`
- `06_pca/*.all.pruned.pca.eigenvec`/`.eigenval`
- `07_missing/*.smiss`/`.vmiss`
- per-step logs in `logs/`

**Dependencies:** bcftools, PLINK 2.0, Python 3 + PyYAML, xargs.

**Validation:** `bash -n` passes. Every step was run with stub `bcftools`/`plink2` binaries that record their arguments. That checked the generated commands, per-chromosome file names, cohort options and step ordering, and caught one variable-scoping bug, now fixed. It has **not** been run on real genotypes in this form.

**Assumption (differs from the original):** the dosage traw uses the variant list of the QC-passed pgen. The original pointed `--extract` at a hand-made `*.GT.traw.variants` file.

## Key choices and why

- **Thresholds:** imputation R² > 0.3 and MAF > 0.001 at the VCF stage, then MAF 0.01, call rate 99% (`--geno 0.01`) and HWE 1×10⁻⁶. All are from the original analysis and are common choices for imputed array data. Review them against your sample size.
- **Build:** TOPMed output is GRCh38. Older hg19 genotypes are lifted with `Liftover.py`. Every downstream input (GWAS, QTLs, LD reference, GTF) must be on the same build.
- **IDs:** rsIDs come from dbSNP 157 with `bcftools annotate`. Variants without an rsID keep `.`, or `CHROM:POS:REF:ALT` where set. Check the per-chromosome no-match count that `CHRPOS_to_RS_dbsnp_157.sh` prints.
- **Alleles:** the effect allele is ALT throughout. The original notes record that PLINK `traw` counts REF unless forced (REF/REF = 2), which is why the effect allele is forced.
- **Ancestry:** PCs come from LD-pruned common SNPs. Add the top PCs as covariates and inspect them for outliers. The wrapper computes PCs but doesn't remove outliers; that is an analysis decision.

## Caveats

- **Merging cohorts imputed separately** keeps only variants present in every file (`bcftools merge` fills the rest with missing calls, which `--geno` then removes). Imputation quality can also differ between cohorts. Consider per-cohort R² before merging.
- **Hard calls vs dosages.** The original notes that `--geno` removes many more variants in dosage mode than in GT mode, so QC runs on hard calls.
