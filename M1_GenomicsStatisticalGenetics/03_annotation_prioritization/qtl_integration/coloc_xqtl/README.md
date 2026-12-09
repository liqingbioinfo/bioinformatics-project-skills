# GWAS × molecular-QTL colocalization (`coloc_gwas_xqtl.R`)

**Purpose.** For every molecular phenotype (CpG, gene, splice event…) tested by tensorQTL in each cell type or tissue, estimate the posterior probability that it shares a causal variant with the GWAS trait (coloc.abf, H4) rather than having a distinct one (H3).

**Provenance:** written by Qing Li. The 2026-12 refactor moved settings into YAML and fixed two edge cases. The analysis logic is unchanged.
- The pre-refactor HPC version is kept unchanged at [`Archive/coloc_gwas_xqtl_pre_config.R`](Archive/coloc_gwas_xqtl_pre_config.R).
- `Archive/` also holds earlier study-specific coloc scripts: GTEx whole-blood eQTL and sQTL (`P2XQTL_*`, which differ only in QTL type and paths) and IBD xQTL (`P3IBD-G-T_*`). The steps below describe the original run's data flow.

## Steps

1. Load the per-chromosome GWAS summary statistics and map their columns to `SNP, A1 (effect), A2, BETA, SE, P, FRQ`.
2. Load the PLINK2 `.pvar` of the QTL genotypes. It attaches `REF`/`ALT` to each QTL variant; `ALT` is the allele that tensorQTL's `slope` refers to.
3. For each cell type, read the tensorQTL `cis_qtl_pairs` files (parquet or text). Then, for each phenotype:
   1. Intersect the variants with the GWAS.
   2. **Harmonize alleles** (`matching_xqtls_and_gwas()` in [`coloc_gwas_xqtl_support.R`](coloc_gwas_xqtl_support.R)):
      - flip the QTL beta for swapped alleles
      - accept strand complements
      - **drop strand-ambiguous A/T and C/G SNPs** and unmatched alleles, reporting both counts
   3. Drop duplicates and SNPs with missing values; compute MAF from the GWAS frequency.
4. **Checkpoint:** skip the phenotype if fewer than `min_overlap_snps` (50) SNPs remain. The skipped phenotype still gets a row of `NA`s.
5. Run `coloc.abf` with the GWAS as `cc` (N from the config) and the QTL as `quant` (N from the config), using explicit priors p1/p2/p12.
6. Write a per-cell summary of all phenotypes. Write the per-SNP posteriors only for phenotypes with PP.H4 above `pp_h4_details_threshold` (0.5).

## Configuration and run

Config: [`config/coloc_gwas_xqtl.example.yaml`](config/coloc_gwas_xqtl.example.yaml). It holds the GWAS file template and column map, one entry per QTL resource (sample size, cell types, QTL and pvar templates), the coloc priors and thresholds, and the output root. The sample sizes and cell lists are the original study's values.

```bash
Rscript coloc_gwas_xqtl.R --config config/my_coloc.yaml --dataset eQTLs_UVA
# Slurm: one job per dataset
for ds in mQTLs_UVA mQTLs_GTEx eQTLs_UVA eQTLs_GTEx; do
  sbatch --mem=40G --time=24:00:00 --wrap "Rscript coloc_gwas_xqtl.R --config config/my_coloc.yaml --dataset $ds"
done
```

**Dependencies:** R with `yaml`, `data.table` and `coloc`. Add `arrow` for `.parquet` QTL files. The synthetic test used coloc 6.0.3. Record the coloc version with your results; the script writes `sessionInfo.txt`.

**Outputs** in `<OUTPUT.root>/<dataset>/`:
- `<cell>coloc.500K.sum.csv`: `cell, phenotype_id, nsnps, PP.H0.abf … PP.H4.abf`, one row per phenotype, with `NA`s where it was skipped
- `<phenotype_id>.coloc.details.csv`: per-SNP posteriors, written only when PP.H4 > 0.5
- `sessionInfo.txt`

## Validation

[`tests/make_synthetic_inputs.R`](tests/make_synthetic_inputs.R) simulates 200 variants with three phenotypes, plus allele flips, strand-ambiguous SNPs and allele mismatches. Running the pipeline on it returned the expected pattern:
- shared causal variant → PP.H4 ≈ 1
- distinct causal variants → PP.H3 ≈ 1
- the sparse phenotype was skipped
- a cell with no files was skipped
- 5 ambiguous and 3 mismatched SNPs were removed, leaving 192 of 200

This tests the code path only. The refactored script has **not** been re-run on the original cohorts.

```bash
Rscript tests/make_synthetic_inputs.R /tmp/coloc_test
Rscript coloc_gwas_xqtl.R --config /tmp/coloc_test/test_config.yaml --dataset SYN
```

## Caveats

- **The region tested is the tensorQTL cis window** used when mapping the QTLs. `flank_label_bp` only labels the output file.
- **Single-causal-variant assumption.** A locus with several independent signals can give low H4 even when one signal is shared. Consider conditional or SuSiE-based coloc for such loci.
- **coloc.abf is sign-invariant.** It doesn't test the direction of effect. Allele alignment still matters for MAF, and it matters for any later directional analysis (SMR or MR).
- **The GWAS is passed as `type: cc` with beta and varbeta,** so no case fraction is needed. The QTL `sdY` is estimated from MAF and N, which is why coloc warns `estimating sdY`. Supply `sdY` if the phenotype was standardized.
- **`FRQ` is flipped on QTL allele flips** in the support function. That doesn't change MAF (it's symmetric), so the results are unaffected, but `FRQ` in the merged table shouldn't be reused as an effect-allele frequency.
- **Matching samples or ancestry:** the GWAS should match the QTL panel's ancestry (EUR in the original analysis).
