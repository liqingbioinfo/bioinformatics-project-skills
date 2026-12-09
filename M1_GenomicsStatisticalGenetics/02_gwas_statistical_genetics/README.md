# Part 2 · GWAS and statistical genetics

**Purpose.** Get from genotypes or published summary statistics to well-defined association signals: QC'd and harmonized inputs, association tests, meta-analysis across studies and ancestries, independent loci, and supporting heritability and heterogeneity estimates.

```
imputed VCFs / WGS ─> genotype_qc_imputation/ ─> association/ (REGENIE) ─┐
published GWAS summary stats ─> harmonize (notes/) ──────┴─> meta_analysis/ ─> ld_clumping/ ─> lead variants ─> fine_mapping/ ─> credible sets ─> Part 3
                                                             heritability/ · heterogeneity/ · plots/
```

| Folder | Content | Status · provenance |
| --- | --- | --- |
| [`genotype_qc_imputation/`](genotype_qc_imputation/) | Imputation procedure; **config-driven** imputed-genotype QC; rsID annotation; liftover | Qing Li. Wrapper stub-tested |
| [`meta_analysis/`](meta_analysis/) | IBD/CD/UC METAL meta-analysis (EUR; EAS+EUR) and novel-locus selection, with a step-by-step run sheet | Co-developed with a lab colleague. Run logs present |
| [`ld_clumping/`](ld_clumping/) | **Config-driven** PLINK clumping with a missing-reference QC report | Qing Li (generalizes the co-developed IBD clumping scripts) |
| [`fine_mapping/`](fine_mapping/) | **Config-driven** SuSiE-RSS fine-mapping of lead ± 500 kb loci: PIPs, 95% credible sets, LD-mismatch diagnostics | Qing Li, 2026-12. Not yet run; end-to-end check in [`../worked_example/`](../worked_example/chr22_1000G_EUR/) |
| [`association/`](association/) | [`regenie/`](association/regenie/): **config-driven** case-control GWAS for large WGS cohorts (REGENIE step 1 + Firth step 2, with input checks and λGC summary). `skat.R`: SKAT gene-set test with an EMMAX kinship null model (a `setwd` bug was fixed in 2026-12) | REGENIE: Qing Li, stub dry run only. SKAT: Qing Li, study-specific |
| [`heritability/`](heritability/) | GCTA (GREML), LDAK (SumHer, BLD-LDAK and thin models; REML) and LDSC command notes (`gcta_ldak_ldsc_heri.md`) | **Command notes**, not a workflow · Qing Li (WTCCC / edLMM revision analyses) |
| [`heterogeneity/`](heterogeneity/) | `Heterogenity_I2_Q_pQTLs.R` | Qing Li. Study-specific paths. `sbatch.sh` submits it. Allele check and closed-form FE/Q/I² fixed 2026-12; `tests/` checks them against metafor |
| [`plots/`](plots/) | Manhattan plots for GWAS and TWAS | `manhatan_ggplot_twas.R`: Qing Li. `manhatan_ggplot.R`: co-developed (Guo lab) |
| [`notes/`](notes/) | `Genotype_GWAS_Phenotype_process.md`: practical notes on PLINK formats, allele coding, liftover, rsID mapping (ANNOVAR), summary-statistic conversions (β/SE/Z/OR/P, λGC), EMMAX, phenotype files | Qing Li. Reference notes |

`heterogeneity/Heterogenity_I2_Q_pQTLs.R` runs, for each SNP, a two-study fixed-effect meta-analysis of pQTL effects (closed form, identical to `metafor::rma(method = "FE")`) after aligning both studies to the counted allele. SNPs whose alleles don't match are dropped and counted. It reports the pooled β, SE and P plus Cochran's Q, Q p-value and I². Per protein, it then summarizes the fraction of SNPs with Q p < 0.05 and the median I².

## Key choices and how they are handled

- **Genome build.** All current workflows use GRCh38/hg38. Inputs on hg19 are lifted (`Liftover.py`, `1_liftover.R`) before merging. The LD reference, GWAS, QTLs and GTF must match; each config states `BUILD`.
- **Allele harmonization.** Record the effect allele for every input. The meta-analysis records it per study in the METAL configs. The genotype exports force ALT as the effect allele. Coloc (Part 3) and MR (Part 4) flip betas for swapped alleles and drop strand-ambiguous SNPs.
- **Ancestry.** The meta-analysis is split by ancestry (EUR, then EAS+EUR). Clumping uses ancestry-matched 1000G panels. Genotype PCs are computed for covariates.
- **Significance, lead variants and loci.**
  - **Genome-wide significance:** P < 5×10⁻⁸.
  - **Lead variant:** the smallest-P variant of its clump, approximately independent of other leads. Use LD clumping at r² < 0.1 within 500 kb; the original IBD analysis used r² 0.6, which can leave several leads per locus.
  - **Locus:** lead ± 500 kb, with overlapping windows merged into one region.
  - **Signal:** one 95% credible set from fine-mapping. A locus can hold several.
  - **Novel locus:** more than 500 kb from reported variants.

## Interpretation limits

- An association is not causation. A lead variant from clumping is not the causal variant. [`fine_mapping/`](fine_mapping/) narrows each locus to credible sets, but a credible set is a statistical statement that depends on the LD reference matching the GWAS sample.
- Fixed-effect meta-analysis assumes a common effect. Report Q and I² for lead variants.
- Heritability estimates depend on the model (GCTA vs LDAK vs LDSC differ by design). The notes record commands, not results.

TWAS/PWAS model training and expression preprocessing are in [M2](../../M2_BulkTranscriptomics/03_transcriptome_wide_associaitons_stidues/) and are not repeated here.
