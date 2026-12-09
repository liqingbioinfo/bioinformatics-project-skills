# Variant annotation: consequence (VEP) and population frequency (gnomAD)

**Purpose.** Add predicted functional consequence and population allele frequencies to a VCF, so that variants can be filtered and interpreted against an explicit, versioned reference.

**Status: template.** No annotation run is recorded in this repository. Earlier material only *described* VEP, LOFTEE and gnomAD annotation, in a methods paraphrase in [`../../02_gwas_statistical_genetics/notes/Genotype_GWAS_Phenotype_process.md`](../../02_gwas_statistical_genetics/notes/Genotype_GWAS_Phenotype_process.md) §8. The ANNOVAR and dbSNP steps in Part 2 only convert chr:pos to rsID. That is identifier harmonization, not functional annotation.

> **DeepVariant** is a germline *variant caller*, not an annotation resource. It's configured in Part 1 ([`../../01_variant_calling/`](../../01_variant_calling/)).

## Workflow

nf-core/sarek with `step: annotate`, which starts from existing sorted, bgzipped VCFs. Config: [`config/sarek_annotate.params.yaml`](config/sarek_annotate.params.yaml), with keys checked against the sarek 3.12.0 schema.

1. **Input.** Samplesheet with columns `patient,sample,vcf`. VCFs must be sorted, on GRCh38, and use the same chromosome naming as the annotation files.
2. **`vep`.** Ensembl VEP with the offline cache. With `genome: GATK.GRCh38`, sarek 3.12.0 sets `vep_genome: GRCh38`, `vep_species: homo_sapiens` and `vep_cache_version: 116`.
3. **`bcfann`.** `bcftools annotate` copies the chosen INFO fields from a gnomAD sites VCF:
   - `bcftools_annotations` and its `.tbi`: the gnomAD sites VCF
   - `bcftools_columns`: which fields to copy
   - `bcftools_header_lines`: their `##INFO` definitions
4. **Checkpoints.**
   - Confirm the VEP cache version and gnomAD release in the output VCF header.
   - Compare the share of variants with a gnomAD match against expectation: a low match rate usually means a build or chromosome-naming mismatch.
   - Spot-check a few known variants.

```bash
nextflow run nf-core/sarek -r 3.12.0 -profile singularity \
  -params-file config/sarek_annotate.params.yaml -resume
```

**Expected outputs:** `annotation/<sample>/` with VEP-annotated and bcftools-annotated VCFs and their indexes, plus VEP summary HTML in `multiqc/`.

## Choices and caveats

- **`--filter_common` removed.** sarek's default VEP arguments include `--filter_common`, which drops variants whose co-located known variant has a global frequency above 1%. That suits rare-variant filtering, but it would silently remove most GWAS variants, so the template overrides `vep_custom_args`.
- **Pick the ancestry-matched frequency.** Choose a gnomAD frequency that matches the cohort (for example the NFE or EAS fields), not only the global AF, and record the gnomAD release.
- **Consequence prediction applies mainly to coding and splice variants.** Most GWAS lead variants are non-coding, so their consequence is usually "intron" or "intergenic". Use the QTL integration in [`../qtl_integration/`](../qtl_integration/) for those.
- **Plugins are off.** LOFTEE, dbNSFP and SpliceAI (`vep_loftee`, `vep_dbnsfp`, `vep_spliceai`) need extra data files and aren't enabled here.
