# LD clumping (`run_ld_clumping.sh`)

**Purpose.** Reduce genome-wide significant variants to approximately independent index variants by grouping variants in LD around the most significant one. Clumping selects loci; it does not fine-map them.

**Provenance.** This script replaces the six per-ancestry scripts of the co-developed IBD pipeline in [`../meta_analysis/ibd_metal_pipeline/src_clean/`](../meta_analysis/), which are kept unchanged. It applies the same PLINK settings and steps (duplicate-ID exclusion, per-chromosome clumping, concatenation). Qing Li added the YAML config, input checks and the missing-variant QC table in 2026-12.

## Steps and checkpoints

1. **Check inputs** before anything runs: the PLINK binary, every reference `.bim`, and every GWAS file.
2. **Exclude reference variants whose IDs appear more than once** (as in the original).
3. **Run PLINK 1.9 `--clump` per chromosome** with `p1`, `p2`, `r2` and `kb` from the config.
4. **Concatenate** the per-chromosome `.clumped` files.
5. **QC table** `clumping_input_qc.tsv`: for each GWAS file, the number of variants with P < p1, and how many of them are absent from the whole reference panel or have duplicated IDs. Those variants can't be clumped. PLINK's own warnings don't give this number: each per-chromosome run reads the genome-wide GWAS file, so it also reports variants on *other* chromosomes as "missing". That's why the original logs show large "missing" counts.

## Configuration and run

Config: [`config/ld_clumping.example.yaml`](config/ld_clumping.example.yaml). It sets the reference-panel template (`chr{chrom}`), the GWAS directory and files, the SNP and P column names, clumping thresholds and the output directory. The thresholds are the original analysis values: p1 = 5×10⁻⁸, r² = 0.6, 500 kb.

```bash
bash run_ld_clumping.sh config/my_clumping.yaml
sbatch --mem=40G --time=24:00:00 run_ld_clumping.sh config/my_clumping.yaml
```

**Inputs:** whitespace-delimited GWAS files with a header containing the SNP and P columns; IDs must match the reference `.bim`. Also a per-chromosome PLINK reference panel on the same build.

**Outputs** in `OUTPUT.dir`:
- `<gwas>_chr<N>_clumped.clumped` and its `.log`
- `<gwas>_all_clumped.clumped`
- `exclude/duplicate_ids_chr<N>.txt`
- `clumping_input_qc.tsv`

**Dependencies:** PLINK 1.9, Python 3 with PyYAML (for [`../../config/yaml_get.py`](../../config/yaml_get.py)), awk.

**Validation:**
- With a stub PLINK on a toy reference, the duplicate-ID exclusion and QC counts were correct (4 significant variants: 2 absent, 1 duplicated → 3 reported).
- With PLINK 1.9 (built from source) on a simulated 2-chromosome panel with 4 LD blocks, it returned the expected one index variant per block and a missing count of 0.
- It has not been run on real GWAS data.

## Choices and caveats

- **Ancestry-matched reference.** LD differs between populations. Use a panel matching the GWAS; for multi-ancestry meta-analyses no single panel is correct.
- **r² = 0.6 is permissive.** It can leave more than one index variant per locus. The original IBD analysis used it.
- **For lead variants that feed fine-mapping or Part 3, use r² 0.1 within 500 kb.** M1 defines a lead variant as the smallest-P variant of its clump, approximately independent of the other leads, and a locus as lead ± 500 kb with overlapping windows merged. See [`../fine_mapping/`](../fine_mapping/), which reads the concatenated `.clumped` file directly.
- **The concatenated file repeats the header** for every chromosome, as the original did. Drop the extra header lines when reading it.
