# M2 · 02 Quantitative trait loci (QTL) mapping · tutorial

**Purpose.** Map genetic variants associated with a molecular phenotype. One workflow covers every modality M2 produces:

| Modality | Typical QTL name |
| --- | --- |
| Gene expression | eQTL |
| Protein abundance | pQTL |
| Splicing | sQTL |
| Alternative polyadenylation (APA) | 3′aQTL |
| DNA methylation | meQTL |

**Input:** a features × samples matrix plus genotypes.
**Output:** cis-QTLs (nominal pairs, and one permutation-tested top variant per feature) and trans-QTLs, from [tensorQTL](https://github.com/broadinstitute/tensorqtl) 1.0.10.

The modality changes three choices only: the normalization (stage 1), how a feature gets a genomic position (stage 5), and some thresholds. Everything else is shared.

```
phenotype matrix ─► 1 prepare ─► full + complete-case matrices, covariates (genotype IDs, one cohort)
                     2 hidden factors (PCA or PEER) on the complete-case matrix ─► covariates + factors
                     3 residualize every feature on covariates + factors ─► residuals (NA kept)
                     4 filter / impute: features with ≤ max_missing gaps are kept and filled
                     5 positions (gene TSS or feature coordinates) ─► tensorQTL phenotype BED
genotypes (pgen) ─► 6 tensorQTL: cis nominal · cis permutation (FDR) · trans
```

## Quick start (fresh clone, e.g. on an HPC login node)

```bash
git clone <your repository URL> && cd <repo>/M2_BulkTranscriptomics/02_quantitative_trait_loci
bash setup_env.sh                       # pyenv + .venv with the tested packages (see "Environment")
source .venv/bin/activate
module load plink2                      # or any plink2 on PATH (module name varies by cluster)
bash tests/run_test.sh "$PWD/work"      # toy example, ~2 minutes on CPU; ends with PASS
# your data: copy the template, fill in the inputs, run the stages in order
cp config/qtl.example.yaml config/my_cohort.yaml
for s in 1_prepare_phenotype 2_hidden_factors 3_residualize 4_filter_impute 5_phenotype_bed; do
  python $s.py --config config/my_cohort.yaml
done
python 6_qtl_map.py --config config/my_cohort.yaml --mode cis       # then --mode trans if wanted
```

**On a cluster, one job per chromosome:** run `6_qtl_map.py --mode cis --chrom $CHR` (for example as a SLURM array over CHROMS); each job writes its own nominal and permutation files. Then run `6_qtl_map.py --mode cis_fdr` once, to combine the permutation results and calibrate the FDR across all chromosomes. The test confirms that this gives the same result as the whole-genome run.

Every stage reads the same YAML, prints what it kept and dropped, and writes to `OUTPUT.dir/<stage>/<COHORT>.*`. A stage finds the previous stage's output by itself, so the config names input files only. Most stages accept `--dry-run`.

**Reruns are guarded:** a stage stops if its input is older than the files that input was built from (for example, stage 3 was rerun but stage 4 was not), so stale results are never combined silently. Rerun the stages in order from the first one you changed.

## The stages

| # | Script | What it does | Main output |
| --- | --- | --- | --- |
| 1 | `1_prepare_phenotype.py` | Reads the matrix and maps sample labels to genotype IDs (field trimming and/or a map file). Keeps samples with phenotype, covariates and genotypes (and in the subject list, if given). Drops sparse features and normalizes | `1_phenotype/<C>.phenotype.full.csv` (NA kept), `.phenotype.complete.csv`, `.covariates.csv` |
| 2 | `2_hidden_factors.py` | Hidden factors on the complete-case matrix. **PCA** (default; number of PCs by the Buja–Eyuboglu permutation rule) or **PEER** (`peertool`; 15/30/45/60 factors by sample size) | `2_hidden_factors/<C>.covariates_and_factors.txt` (terms × samples) |
| 3 | `3_residualize.py` | Per-feature OLS on intercept + covariates + factors, over that feature's observed samples. Residuals are NA where the input was NA | `3_residuals/<C>.residuals.csv` |
| 4 | `4_filter_impute.py` | Prints how many features each missingness threshold keeps. Keeps features with ≤ `max_missing` gaps and fills those gaps (median, mean or kNN) | `4_filter_impute/<C>.residuals.filtered.csv`, missingness report |
| 5 | `5_phenotype_bed.py` | Gene-level features get the gene TSS from a GTF (gene_id → gene_id without version → gene_name, optionally through a feature map). Other features use their coordinates from a positions file. Chromosome names follow the genotype `.pvar` | `5_bed/<C>.phenotype.bed.gz`, `.feature_positions.tsv` (how each feature was placed) |
| 6 | `6_qtl_map.py` | tensorQTL cis nominal (all pairs in the window), cis permutation (beta-approximated, **one** FDR across all chromosomes), trans (cis pairs within 5 Mb removed). Genotypes are loaded once per chromosome. `--chrom` + `--mode cis_fdr` split the work across jobs | `6_qtl/<C>.cis_qtl_pairs.<chr>.parquet`, `<C>.cis_qtl.txt.gz`, `<C>.trans_qtl_pairs.<chr>.parquet` |

`qtl_common.py` holds the shared helpers, including `paths()`, which defines every output file name. `peer_func.py` wraps `peertool` for stage 2.

## By modality

| Modality (upstream) | Stage-1 input | `normalization` | Stage-5 `source` | Notes |
| --- | --- | --- | --- | --- |
| **Expression** (M2/01, nf-core/rnaseq) | TMM-normalized expression (e.g. edgeR) of genes passing the usual eQTL filters (TPM > 0.1 and ≥ 6 reads in ≥ 20% of samples) | `int` | `gtf_tss` | The standard eQTL protocol. Run the expression filters before stage 1 |
| **Protein**, mass spectrometry | Protein intensities | `log2_median` (raw), or `none` if already normalized | `gtf_tss`; `feature_map_file` for UniProt entry names → genes | Missingness is left-censored (low abundance). Keep `max_missing` small, or impute before stage 2 |
| **Protein**, affinity (Olink NPX, SomaScan) | NPX or log RFU | `none` (NPX is log2) or `int` | `gtf_tss` (map assay ID → gene) | Treat assays below LOD by the platform's guidance |
| **Splicing** (LeafCutter; rnasplice `leafcutter: true`) | Intron-excision ratios from `prepare_phenotype_table.py` | `none` (already standardized and normalized) | `file`: intron coordinates | sQTL studies often group introns by gene for the permutation test (tensorQTL `group_s`); this workflow tests each intron |
| **APA** (M2/01/APA, DaPars2) | PDUI matrix (3′UTR × sample) | `int`, with `min_observed_fraction: 0.5` and kNN imputation in stage 4 | `file`: the 3′UTR interval from the `Loci` column | Follows the 3′aQTL convention (filter, impute, INT); see the DaPars2 3aQTL-pipe |
| **Methylation** (arrays) | M-values | `none` or `int` | `file`: CpG position (`start = pos − 1`, `end = pos`) | Adjust for cell-type composition (add estimates to `COVARIATES`) |

**Positions file** (`source: file`): tab-separated, with a header `feature_id chr start end` in BED convention (0-based start). For an interval feature, tensorQTL measures the cis window from both ends.

## Choices and checks

- **Sample IDs:**
  - Stage 1 turns phenotype sample labels into the genotype `.psam` IIDs; tensorQTL matches by name.
  - Check the counts it prints at each cohort filter.
- **Covariates:**
  - Use genotype PCs from the cohort itself, plus sex, age and known technical factors.
  - Text covariates (e.g. `SEX = female/male`) are one-hot encoded by stage 1, with the first level alphabetically as the reference.
  - Stage 1 warns about constant covariates; stage 2 warns about a rank-deficient design.
- **Hidden factors:**
  - Too few leave confounding; too many remove real signal (including trans effects, which often act through broad factors).
  - PCA with the permutation rule is a sound default (Zhou et al., *Genome Biology* 2022). PEER is kept for consistency with earlier PEER-based analyses.
- **Residualize, or give tensorQTL the covariates; never both.**
  - Stage 6 passes no covariates, because its phenotype is the stage-3 residual.
  - `--covariates` exists only for a non-residual phenotype.
- **Missing values:**
  - tensorQTL accepts none. Imputed cells are counted as observed and overstate the residual degrees of freedom, so keep `max_missing` small and report it.
- **FDR:**
  - With R `qvalue` available through `rpy2`, stage 6 reports Storey q-values (`qval`).
  - Without it, it reports Benjamini–Hochberg on `pval_beta` (`pval_beta_bh`), which is more conservative.
  - The method used is printed.
- **Chromosome names:**
  - plink2 writes `1`, not `chr1`, unless told otherwise. Stage 5 reads the `.pvar` and names BED chromosomes the same way.
- **Trans results:**
  - Stage 6 writes pairs below `trans.pval_threshold`, not a calibrated FDR.
  - Small cohorts have little power for trans-QTLs; treat hits as candidates needing replication.

## Environment

One environment per project (M1 convention): `pyenv` pins the Python version, a `.venv` holds the packages.

| File | Role |
| --- | --- |
| [`setup_env.sh`](setup_env.sh) | Installs Python 3.13.18 with pyenv (or uses `PYTHON_BIN`), creates `.venv/`, installs torch (CPU build by default; `TORCH_CUDA=1` for the CUDA build on GPU nodes) and then the exact tested packages |
| [`requirements.lock`](requirements.lock) | The full tested package set, installed with `--no-deps` |
| [`requirements.txt`](requirements.txt) | The top-level packages, for reading |
| `.python-version` | Written by pyenv; commit it |

**On an HPC cluster:**
- **pyenv** installs into your home directory without admin rights (`curl -fsSL https://pyenv.run | bash`). Building Python needs a compiler, so load the cluster's GCC module first.
- **Or skip pyenv:** if the cluster has a Python 3.13 module, run `PYTHON_BIN=$(which python3.13) bash setup_env.sh`.
- **Downloads:** compute nodes often have no internet, so run `setup_env.sh` on a login node.
- **plink2** (to convert VCF to pgen) is not a Python package: use the cluster module or a static binary.
- **q-values:** optional. They need R with `qvalue` plus `rpy2`; otherwise stage 6 uses Benjamini–Hochberg and says so.

**Package note:** `pandas-plink` (a tensorQTL dependency) declares `numpy<2`, but the current `pyarrow` needs NumPy 2. The lock file pins the combination that was tested (NumPy 2.2.6, pandas-plink 2.3.2, tensorQTL 1.0.10) and is installed with `--no-deps`, so pip doesn't try to resolve that conflict.

## Validation

### Toy example

The toy example is **entirely simulated** by [`tests/make_synthetic_data.py`](tests/make_synthetic_data.py). It contains no real people or measurements: genotypes, phenotypes and covariates are random numbers with planted effects, and samples are named `TOY0000`–`TOY0239`. The folder's `.gitignore` excludes data tables, genotypes and results, so only code and configs go to GitHub.

[`tests/run_test.sh`](tests/run_test.sh) runs stages 1–6 on it:
- 240 samples, 2 chromosomes, 300 gene features
- 30 features with a known cis-QTL
- a hidden batch factor
- 0.3% missing values
- plate-style sample labels (`TOY0001-PLATE-X1`) that stage 1 trims

It uses PCA factors and both position routes (`gtf_tss` and `file`).

**Result (2026-12, tensorQTL 1.0.10, CPU),** also from a fresh copy of the folder after `setup_env.sh`, on both routes:
- all 30 simulated cis-QTLs were significant at 5% FDR (BH; R `qvalue` not installed)
- the top variant was the simulated causal variant for 30 of 30
- 2 null features were significant, as expected at a 5% FDR

The test also runs the permutation pass as two per-chromosome jobs plus `--mode cis_fdr`, and checks that the result equals the whole-genome run.

Further checks (2026-12, not part of the test script):
- the PEER route with a stand-in `peertool`
- `--covariates`
- a sample-map file
- `int` normalization
- `RESIDUALS.input: complete`
- a 40-sample cohort
- a text covariate
- refusal of stale stage outputs

Real `peertool` was not available, so the PEER route was checked only with a stand-in that writes PEER's output layout. Nothing here has been re-run on the original cohort.

### A public example with real phenotype values

To show the workflow on real data that anyone may download (for example an open-access proteomics matrix from a public consortium portal, all samples as released):

1. **Phenotype:** use the open-access matrix exactly as downloaded, with its own sample IDs, and cite its source.
2. **Covariates:** generate fully synthetic ones:
   ```bash
   python examples/make_synthetic_covariates.py --phenotype <matrix.tsv> --id-columns <non-sample columns> \
       --keep-fields 2 --out synthetic_covariates.csv
   ```
   This writes `synthetic_sex`, `synthetic_age`, `synthetic_race_B/C` (one-hot) and `synthetic_PC1–5`. They are random draws with a fixed seed, carry no information about the donors, and have null effects by construction.
3. **Stages 1–3** run on this pair. QTL mapping (stages 4–6) needs genotypes, which for human cohorts are usually controlled access.

Never publish real exact ages, race/ethnicity or genotype-derived PCs from a controlled-access release. Don't publish a sample subset chosen with such data either (e.g. one ancestry selected from a protected race field): the sample list alone reveals that attribute, whatever the labels.

## Provenance

The scripts were generalized in 2026-12 by Qing (Leah) Li from an earlier colon-protein PWAS/pQTL pipeline. 

**Data:** keep real phenotype, covariate and genotype files out of the repository. Store them on the cluster and point a copy of the config at them; the `.gitignore` here blocks the common data formats as a safety net.
