# Fine-mapping of GWAS loci (`run_finemap_susie.R`)

**Purpose.** For each GWAS locus, find which variants are likely to be causal. The script estimates a posterior inclusion probability (PIP) for every variant and builds 95% credible sets (CS), one per independent signal, with SuSiE-RSS from summary statistics and an LD reference. It is the step between clumping (which locus?) and Part 3 annotation, coloc and SMR (which gene?).

## How a locus is defined in M1

| Term | Definition | Produced by |
| --- | --- | --- |
| **Lead variant** | The variant with the smallest P in its clump, with P < 5×10⁻⁸. Leads are approximately independent of each other (recommended: r² < 0.1 within 500 kb) | [`../ld_clumping/`](../ld_clumping/) |
| **Locus (region)** | Lead ± 500 kb (`LOCUS.flank_bp`). Windows that overlap are merged into one region, so a signal that produced several leads is fine-mapped once | this script |
| **Signal** | One credible set. A locus can hold several (`SUSIE.L` is the maximum) | this script |

Clumping thresholds decide the leads, not the signals. A locus with two leads may hold one signal, and one lead may hide two. That's why fine-mapping uses the whole merged region, not each lead separately.

## Steps and checkpoints (per region)

1. **Match GWAS variants to the LD reference** by ID and position. Drop, and count in `regions.tsv`:
   - position mismatches (`n_pos_mismatch`): wrong build or IDs
   - strand-ambiguous A/T and C/G SNPs
   - allele mismatches
   Effects are aligned to the reference `.bim` A1 allele; z = BETA/SE.
2. **Signed LD matrix** from PLINK 1.9 (`--r square --keep-allele-order`), on the same alleles as z. Variants monomorphic in the panel are removed.
3. **LD-consistency diagnostics:**
   - `s_ld_mismatch` from `susieR::estimate_s_rss`: near 0 means consistent; above about 0.2, distrust the result.
   - `n_kriging_flagged` from `kriging_rss`: variants whose z disagrees with their LD neighbours. They're often allele errors or a reference that doesn't match the GWAS sample.
4. **`susie_rss(z, R, n, L, coverage = 0.95, min_abs_corr = 0.5)`** gives PIPs and credible sets. `estimate_residual_variance` is TRUE only for in-sample LD (`REFERENCE_PANEL.in_sample`), following the susieR guidance.

## Configuration and run

Config: [`config/finemap_susie.example.yaml`](config/finemap_susie.example.yaml).

```bash
Rscript run_finemap_susie.R --config config/my_finemap.yaml
```

**Inputs**
- GWAS summary statistics, one file per chromosome or one file. Columns: SNP, CHR, BP, A1 (effect allele), A2, BETA, SE, P, optional N.
- Lead variants: the clumping output `*_all_clumped.clumped` can be used as is.
- A PLINK reference panel per chromosome, on the same build and IDs.

**Outputs** in `OUTPUT.dir`:

| File | Content |
| --- | --- |
| `<prefix>.regions.tsv` | One row per region: leads, harmonization QC counts, N, `s_ld_mismatch`, kriging flags, number of CS, convergence, status (`ok`, `skipped: …`, `ERROR: …`) |
| `<prefix>.credible_sets.tsv` | One row per CS: size, coverage, purity (min and mean \|r\|), log10 BF, top variant and its PIP, which leads fall in the CS, member SNPs |
| `<prefix>.pip.tsv.gz` | One row per variant: aligned BETA, z, PIP, CS membership, lead flag, kriging flag |
| `<prefix>.sessionInfo.txt` | Config path and R session |

**Dependencies:** R with `susieR` (≥ 0.12, for `estimate_s_rss` and `kriging_rss`), `data.table`, `yaml`; PLINK 1.9.

## Choices and caveats

- **The LD reference is the main source of error.** In-sample LD (the GWAS genotypes) is best. An external panel of a few hundred people (e.g. 1000G EUR, n = 503) can produce extra or missing credible sets, especially for large GWAS. Check `s_ld_mismatch` and the kriging flags before reading a CS. With only summary statistics and no in-sample LD, prefer a large ancestry-matched panel (e.g. UK Biobank LD matrices for EUR).
- **Meta-analyses** combine samples with different LD and different N per variant. Use per-variant N where available; be stricter with diagnostics.
- **The MHC is excluded by default** (`LOCUS.exclude_regions`). Its extreme LD and polymorphism need dedicated methods.
- **Ambiguous SNPs are dropped.** If a causal variant is A/T or C/G, it can't appear in a CS. Keep them (`HARMONIZATION.drop_ambiguous: false`) only when you're sure both files use the same strand.
- **A CS is a statistical statement** about the variant set under the model, not a functional one. Combine it with annotation (VEP), QTL colocalization and SMR in Part 3. For loci with several CS, use the CS (or `coloc.susie`) rather than `coloc.abf` downstream.

## Validation

- **Not yet run.** Written 2026-12.
- [`../../worked_example/chr22_1000G_EUR/`](../../worked_example/chr22_1000G_EUR/) runs it end to end on public 1000G EUR chr22 genotypes with a simulated trait (three known causal SNPs, one locus with two signals) and checks that the 95% CS contain them.

## Provenance

Qing (Leah) Li, 2026-12. Methods:
- SuSiE: Wang et al., *JRSS-B* 2020
- SuSiE-RSS and the LD diagnostics: Zou et al., *PLoS Genetics* 2022
