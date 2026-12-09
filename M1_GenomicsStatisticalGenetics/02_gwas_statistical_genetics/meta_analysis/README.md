# GWAS meta-analysis and locus selection (IBD example)

**Purpose.** Combine GWAS summary statistics for inflammatory bowel disease (IBD), Crohn's disease (CD) and ulcerative colitis (UC):
- **EUR meta-analysis:** NG 2017, MVP and FinnGen R11
- **EAS + EUR meta-analysis:** adds the 2023 EAS study

Then select genome-wide significant loci and flag those more than 500 kb from previously reported variants.

**Provenance: co-developed with a lab colleague.** The scripts' HPC paths were replaced by `/path/to/...` placeholders in 2026-12 (the project-relative part is kept). The SLURM logs in `src_clean/LD_clump_*/run_logs/` show that the clumping steps were run.

## Start here: `ibd_metal_pipeline/src_clean/`

Run the steps in order. Each R script sets its own input and output paths (`/path/to/...` placeholders); replace them, or move them into a config, before running.

| Step | Script | Input → output | Key decisions |
| --- | --- | --- | --- |
| 1 | `1_liftover.R` | NG 2017 summary stats, GRCh37 → GRCh38 | Build harmonized to GRCh38 before meta-analysis. Unconvertible variants are dropped |
| 2 | `2_pre_meta_process.R` | per-study files → METAL-ready files | Compute BETA/SE where needed. Build a `chr:pos:ref:alt` marker name. Record each study's effect and non-effect allele |
| 3–4 | `3_select_IBD_known_snp.R`, `4_map_IBD_known_snp.R` | previously reported GWAS (P < 5×10⁻⁸) → known-variant list with rsID, REF/ALT, MAF from 1000G | Defines "known" signals for novelty filtering |
| METAL | `metal.sh` + `metal_{cd,uc,ibd}.txt` (EUR); `metal_EAS.sh` + `metal_EAS_*.txt` (EAS+EUR) | formatted studies → `*_META.TBL` | `SCHEME STDERR` (inverse-variance fixed effect). Genomic control off. `ANALYZE HETEROGENEITY` (added 2026-12) writes Cochran's Q and I² per variant (`HetISq`, `HetChiSq`, `HetDf`, `HetPVal`) |
| 5 | `5_select_meta_loci.s1.R` | meta results → P < 5×10⁻⁸ variants | Genome-wide significance |
| 6 | `6_meta_res_process.R` | significant variants → mapped rsID, REF/ALT, MAF | Variant IDs must match the clumping reference |
| Clump | `LD_clump_meta/clumping_*.sh` | significant variants → independent index variants | PLINK 1.9 `--clump-p1 5e-8 --clump-r2 0.6 --clump-kb 500`, EUR or EAS 1000G hg38 reference (ancestry-matched) |
| 7 | `7_select_meta_loci.s2.R` | clumped results → lead variants. Novel = > 500 kb from any known variant | Common vs rare flagged at MAF 0.01, separately by EUR and EAS frequency |
| 8 | `8_GWASmeta_SS_process.R` | full meta summary statistics → rsID, alleles, MAF added | Deliverable summary statistics for downstream use |

The original `src_clean/README` (plain text) has the authors' own one-line description of each script.

**For new clumping runs** use [`../ld_clumping/run_ld_clumping.sh`](../ld_clumping/) with a YAML config. It reproduces the six `clumping_*.sh` scripts (same PLINK settings) and also reports index variants that are missing from the reference panel.

## QC findings and interpretation limits

- **Variants missing from the clumping reference: unknown from the logs.** The `run_logs/*.error` files contain many "top variant … missing from the main dataset" warnings; one reports 1,777 more beyond those listed. Each per-chromosome PLINK run reads the genome-wide GWAS file, so these warnings mostly count variants on *other* chromosomes. They are **not** a measure of true missingness. Variants truly absent from the 1000G reference can't be clumped, so a locus represented only by such variants would be lost. The new clumping script reports the true count across the whole panel (`clumping_input_qc.tsv`).
- **Mixed-ancestry LD.** For the EAS+EUR meta-analysis, clumping was run against both the EUR and EAS panels. Neither panel represents the LD of the combined sample, so compare results and treat borderline loci with caution.
- **Fixed-effect weighting.** Inverse-variance fixed effects assume a common effect across studies. Report heterogeneity for lead variants: the METAL configs now use `ANALYZE HETEROGENEITY` (2026-12), so Q and I² are in the `.TBL` files of a new run. The original run's `.TBL` files don't have them. [`../heterogeneity/`](../heterogeneity/) covers the two-study pQTL case.
- **Allele-flip check.** `AVERAGEFREQ`/`MINMAXFREQ` are still off because not every study has a FREQ column. Turn them on once each study has one: a large spread between `MinFreq` and `MaxFreq` flags a flipped study.
- **Novel isn't the same as causal.** "Novel" here means more than 500 kb from known variants. Clumping does not fine-map, and a lead variant is not the causal variant.
