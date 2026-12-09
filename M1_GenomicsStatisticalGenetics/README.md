# Module 1 · Genomics & Statistical Genetics

Workflows for going from sequencing reads and genotypes to association signals, and from associated variants to candidate genes and causal estimates. Each workflow states its QC checkpoints, its genome-build and allele handling, and the limits of what its results can show.

## How the parts connect

The four parts run in order. Each part's output is the next part's input.

```
 01 Variant calling              reads ──► QC'd VCFs (SNV, indel, SV; CNV with some pipelines)
        │                        nf-core/sarek · raredisease · longraredisease · pacvar · hlatyping
        ▼
 02 GWAS & statistical genetics  genotypes / WGS / summary stats ──► association signals, lead variants, credible sets
        │                        genotype QC · REGENIE · METAL meta-analysis · LD clumping · SuSiE fine-mapping · h² · Q/I²
        ▼
 03 Annotation & prioritization  lead variants ──► candidate genes and molecular traits
        │                        VEP + gnomAD · proximity · coloc · SMR + HEIDI · DepMap
        ▼
 04 Mendelian randomization      prioritized molecular traits ──► causal effect estimates
                                 Wald ratio / IVW · weighted median · MR-Egger · Steiger
```

**Terms used throughout M1.**
- **Lead variant:** the smallest-P variant (P < 5×10⁻⁸) of its LD clump, approximately independent of other leads (clumping r² < 0.1 within 500 kb).
- **Locus:** lead ± 500 kb, with overlapping windows merged.
- **Signal:** one 95% credible set from fine-mapping. A locus can hold several.

| Part | Question | Start here |
| --- | --- | --- |
| **01 · Variant calling & genotyping** | Which variants does each sample carry? | [`01_variant_calling/`](01_variant_calling/) |
| **02 · GWAS & statistical genetics** | Which variants associate with the trait, robustly and across studies? | [`02_gwas_statistical_genetics/`](02_gwas_statistical_genetics/) |
| **03 · Annotation & gene prioritization** | What do the associated variants do, and through which genes or molecular traits? | [`03_annotation_prioritization/`](03_annotation_prioritization/) |
| **04 · Mendelian randomization** | Does a prioritized molecular trait (e.g. a protein) causally affect the disease? | [`04_mendelian_randomization/`](04_mendelian_randomization/) |

**Where to start:**
- From raw sequencing data: Part 01.
- From imputed array genotypes or published summary statistics: Part 02.

## Folder map

```
M1_GenomicsStatisticalGenetics/
├── README.md                        ← you are here
├── config/                          YAML convention + yaml_get.py helper for bash workflows
├── 01_variant_calling/              nf-core pipeline guide (README only; sarek params templates to be added)
├── 02_gwas_statistical_genetics/
│   ├── genotype_qc_imputation/      TOPMed procedure, config-driven genotype QC, rsID mapping, liftover, PLINK notes
│   ├── association/                 regenie/ (WGS case-control GWAS), skat.R
│   ├── meta_analysis/               IBD METAL meta-analysis (Q/I² output), novel-locus selection, run logs
│   ├── ld_clumping/                 lead-variant selection with reference-panel QC
│   ├── fine_mapping/                SuSiE-RSS credible sets for lead ± 500 kb loci
│   ├── heterogeneity/               two-study Q/I² for pQTLs (+ tests/)
│   └── heritability/ · plots/ · notes/   command notes, Manhattan plots, GWAS reference notes
├── 03_annotation_prioritization/
│   ├── variant_annotation/          VEP + gnomAD (sarek annotate) template
│   ├── proximity_gene_links/        window-based gene links (positional evidence only)
│   ├── qtl_integration/             GWAS_leadvar_coloc_SMR/ (coloc + SMR/HEIDI); config/; renv.lock
│   └── gene_evidence_databases/     DepMap and reported-gene utilities
├── 04_mendelian_randomization/      run_mr.R (cis / trans / cis+trans instruments, Steiger, FDR); External_Original/
├── examples/                        end-to-end examples on public data (in development, January 2027)
└── reference_material/              slides (GWAS tools; MR, coloc and SMR)
```

Each part, and each config-driven workflow, has a README covering:
- purpose
- steps with QC checkpoints
- inputs, config, command and outputs
- dependencies
- caveats and provenance

Smaller folders (`heritability/`, `heterogeneity/`, `plots/`, `notes/`) are described in their part's README.

## Quick start

```bash
cd M1_GenomicsStatisticalGenetics/03_annotation_prioritization/qtl_integration
cp config/leadvar_coloc_smr.example.yaml config/my_project.yaml       # edit paths, sample sizes, thresholds
Rscript GWAS_leadvar_coloc_SMR/01_LeadVariants_Profile_lm_complete.R --config config/my_project.yaml --analysis Expr --cohort ALL
# ... steps 01b to 01d: see GWAS_leadvar_coloc_SMR/README.md

# try a tested workflow on simulated data first, e.g.
bash GWAS_leadvar_coloc_SMR/tests/run_synthetic_test.sh /path/to/plink1.9 /tmp/leadvar_test
```

End-to-end examples on public data are in development (see [`examples/`](examples/)).

**Dependencies by language**
- **R:** `yaml`, `data.table`, plus `coloc` (colocalization), `susieR` (fine-mapping) or `TwoSampleMR` (MR) where used.
- **Python 3:** PyYAML; tensorQTL for QTL mapping in `qtl_integration`.
- **Command-line tools:** PLINK 1.9/2.0, bcftools, REGENIE, SMR, METAL, Nextflow.

Each README lists exactly what its workflow needs.

## Analysis environments: one per project

The parts of M1 use different tools (Nextflow pipelines, PLINK and REGENIE, R packages for coloc or MR, tensorQTL in Python). A single environment for 01–04 would pin conflicting versions, so **each analysis project gets its own environment**, created from that project's lock file:

- **R: `renv`.** Each project folder holds an `renv.lock`. To recreate it:
  ```r
  install.packages("renv")
  renv::restore()
  ```
  After installing or upgrading packages, run `renv::snapshot()` and commit the updated `renv.lock`.
  - Example: [`03_annotation_prioritization/qtl_integration/renv.lock`](03_annotation_prioritization/qtl_integration/renv.lock), R 4.5.0 with coloc, susieR, arrow and data.table.
  - Workflows without their own lock file list their R packages in their README.
- **Python: `pyenv`.** Pin the interpreter per project with `pyenv local 3.x.y` (writes `.python-version`). Create a virtual environment and record exact versions:
  ```bash
  python -m venv .venv
  pip install -r requirements.txt
  pip freeze > requirements.lock
  ```
- **Command-line tools** (PLINK 1.9/2, bcftools, REGENIE, SMR, METAL): load them as cluster modules or install from bioconda, and record the versions in the project README. nf-core pipelines are pinned with `-r <version>` and run in containers.

Commit `renv.lock`, `.python-version` and the requirements files. Don't commit `renv/library/` or `.venv/`.


## Practices applied throughout

- **One YAML per analysis.** The config-driven workflows have no hard-coded paths, and each config parameter is commented with its source ([config convention](config/README.md)). No credentials appear in configs. Study-specific scripts had their HPC paths replaced by `/path/to/...` placeholders (2026-12).
- **Build, ID and allele checks before combining data.** Each config states one genome build (`BUILD`). Effect alleles are explicit. The coloc and MR harmonization steps remove strand-ambiguous and allele-mismatched SNPs.
- **QC counts are reported, not hidden.** Examples: SNPs dropped in harmonization, traits skipped for low overlap, lead-variant candidates missing from the LD reference, case and control counts.
- **Evidence is labelled.** Proximity, colocalization, SMR and MR are reported as separate evidence types, each with its limits. A nearby gene is never presented as the causal gene.
- **Established tools, pinned versions.** nf-core pipelines are run with `-r <version>`. The MR and fine-mapping workflows write `sessionInfo.txt`. The tool versions used or checked against (PLINK 1.9, SMR 1.3.1, REGENIE v4.1, tensorQTL 1.0.10) are stated in the workflow READMEs.

## Contributors
- **Qing Li:** written by Qing (Leah) Li.
- **Co-developed:** developed with members of [Dr. Xingyi Guo's lab](https://www.guoxlab.org/).