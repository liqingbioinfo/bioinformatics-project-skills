# Module 1 · Genomics & Statistical Genetics

Workflows for going from sequencing reads and genotypes to association signals, and from associated variants to candidate genes and causal estimates. Each workflow states its QC checkpoints, its genome-build and allele handling, and the limits of what its results can show.

## How the parts connect

The four parts run in order. Each part's output is the next part's input.

```
 01 Variant calling              reads ──► QC'd VCFs (SNV, indel, SV; CNV with some pipelines)
        │                        nf-core/sarek · raredisease · longraredisease · pacvar · hlatyping
        ▼
 02 GWAS & statistical genetics  genotypes / WGS / summary stats ──► association signals, lead variants
        │                        genotype QC · REGENIE · METAL meta-analysis · LD clumping · h² · Q/I²
        ▼
 03 Annotation & prioritization  lead variants ──► candidate genes and molecular traits
        │                        VEP + gnomAD · proximity · coloc · SMR + HEIDI · DepMap
        ▼
 04 Mendelian randomization      prioritized molecular traits ──► causal effect estimates
                                 Wald ratio / IVW · weighted median · MR-Egger
```

| Part | Question | Start here |
| --- | --- | --- |
| **01 · Variant calling & genotyping** | Which variants does each sample carry? | [`01_variant_calling/`](01_variant_calling/) |
| **02 · GWAS & statistical genetics** | Which variants associate with the trait, robustly and across studies? | [`02_gwas_statistical_genetics/`](02_gwas_statistical_genetics/) |
| **03 · Annotation & gene prioritization** | What do the associated variants do, and through which genes or molecular traits? | [`03_annotation_prioritization/`](03_annotation_prioritization/) |
| **04 · Mendelian randomization** | Does a prioritized molecular trait (e.g. a protein) causally affect the disease? | [`04_mendelian_randomization/`](04_mendelian_randomization/) |

**Where to start:**
- From raw sequencing data: Part 01.
- From imputed array genotypes or published summary statistics: Part 02.

## Find an analysis

| I want to… | Go to | Start with | Status |
| --- | --- | --- | --- |
| Call germline SNVs, indels and SVs | [`01_variant_calling/`](01_variant_calling/) | `config/sarek_germline.params.yaml` | Template |
| Call somatic variants (tumor–normal) | [`01_variant_calling/`](01_variant_calling/) | `config/sarek_somatic_pair.params.yaml` | Template |
| Call rare-disease, long-read, PacBio HiFi or HLA variants; benchmark callers | [`01_variant_calling/`](01_variant_calling/) | §1 "Choose a pipeline" (raredisease, longraredisease, pacvar, hlatyping, variantbenchmarking) | Guide only |
| QC imputed genotypes and compute PCs | [`02_…/genotype_qc_imputation/`](02_gwas_statistical_genetics/genotype_qc_imputation/) | `run_genotype_qc.sh` | Config-driven · stub-tested |
| Run a case-control GWAS in a large WGS cohort | [`02_…/association/regenie/`](02_gwas_statistical_genetics/association/regenie/) | `run_regenie_gwas.sh` | Config-driven · dry run |
| Run a rare-variant gene-set test (SKAT) | [`02_…/association/`](02_gwas_statistical_genetics/association/) | `skat.R` | Study-specific |
| Meta-analyse GWAS across studies and ancestries | [`02_…/meta_analysis/`](02_gwas_statistical_genetics/meta_analysis/) | `src_clean/` steps 1–8 | Study-specific · run logs |
| Select independent lead variants | [`02_…/ld_clumping/`](02_gwas_statistical_genetics/ld_clumping/) | `run_ld_clumping.sh` | Config-driven · tested on simulated data |
| Estimate heritability (GCTA, LDAK, LDSC) | [`02_…/heritability/`](02_gwas_statistical_genetics/heritability/) | `gcta_ldak_ldsc_heri.md` | Command notes |
| Test cross-study heterogeneity (Q, I²) | [`02_…/heterogeneity/`](02_gwas_statistical_genetics/heterogeneity/) | `Heterogenity_I2_Q_pQTLs.R` | Study-specific |
| Draw Manhattan plots | [`02_…/plots/`](02_gwas_statistical_genetics/plots/) | `manhatan_ggplot*.R` | Study-specific |
| Annotate consequences and gnomAD frequencies | [`03_…/variant_annotation/`](03_annotation_prioritization/variant_annotation/) | `config/sarek_annotate.params.yaml` | Template |
| List genes near lead variants | [`03_…/proximity_gene_links/`](03_annotation_prioritization/proximity_gene_links/) | `proximity_genes.R` | Config-driven · tested on synthetic data |
| Colocalize GWAS with eQTL/mQTL | [`03_…/qtl_integration/coloc_xqtl/`](03_annotation_prioritization/qtl_integration/coloc_xqtl/) | `coloc_gwas_xqtl.R` | Config-driven · tested on synthetic data |
| Colocalize GWAS with pQTLs | [`03_…/qtl_integration/coloc_pqtl/`](03_annotation_prioritization/qtl_integration/coloc_pqtl/) | `coloc_pQTLs_eQTLs_GWAS.R` | Study-specific |
| Run SMR + HEIDI | [`03_…/qtl_integration/smr/`](03_annotation_prioritization/qtl_integration/smr/) | README (scripts are in [M6](../M6_TherapeuticTargetsDrugs_EHR/IPTW_EHR_local/lead_variants_proteins/)) | Study-specific |
| Add gene-level context (DepMap, reported genes) | [`03_…/gene_evidence_databases/`](03_annotation_prioritization/gene_evidence_databases/) | `FunctionalBasic.R` | Utilities |
| Estimate a causal effect (two-sample MR) | [`04_mendelian_randomization/`](04_mendelian_randomization/) | `run_mr.R` | Config-driven · tested on simulated data |

**What the status labels mean**
- **Config-driven:** reads one YAML config. Copy the `*.example.yaml`, replace the `/path/to/...` placeholders, then run.
- **Tested on synthetic/simulated data**, **stub-tested** or **dry run:** the code path was exercised. No real result was reproduced.
- **Template:** parameters for an established pipeline (nf-core/sarek 3.12.0), checked against its parameter schema but not run here.
- **Guide only:** a documented pipeline choice (version and tools checked on nf-co.re), with no config in this repository.
- **Study-specific:** the original analysis script, with hard-coded HPC paths. Read it as a record of the method.

No workflow in M1 is claimed to be production-ready.

## Folder map

```
M1_GenomicsStatisticalGenetics/
├── README.md                        ← you are here
├── config/                          YAML convention + yaml_get.py helper for bash workflows
├── 01_variant_calling/              nf-core pipeline guide; sarek germline & somatic templates
├── 02_gwas_statistical_genetics/
│   ├── genotype_qc_imputation/      TOPMed procedure, genotype QC, rsID mapping, liftover
│   ├── association/                 regenie/ (WGS case-control GWAS), skat.R
│   ├── meta_analysis/               IBD METAL meta-analysis and novel-locus selection
│   ├── ld_clumping/                 lead-variant selection with reference-panel QC
│   └── heritability/ · heterogeneity/ · plots/ · notes/
├── 03_annotation_prioritization/
│   ├── variant_annotation/          VEP + gnomAD (sarek annotate) template
│   ├── proximity_gene_links/        window-based gene links (positional evidence only)
│   ├── qtl_integration/             coloc_xqtl/ · coloc_pqtl/ · smr/
│   └── gene_evidence_databases/     DepMap and reported-gene utilities
├── 04_mendelian_randomization/      run_mr.R (cis / trans / cis+trans instruments); External_Original/
└── reference_material/              slides and tutorials
```

Each part, and each config-driven workflow, has a README covering:
- purpose
- steps with QC checkpoints
- inputs, config, command and outputs
- dependencies
- caveats and provenance

Smaller folders (`heritability/`, `heterogeneity/`, `plots/`, `notes/`, `coloc_pqtl/`) are described in their part's README.

## Quick start

```bash
cd M1_GenomicsStatisticalGenetics/03_annotation_prioritization/qtl_integration/coloc_xqtl
cp config/coloc_gwas_xqtl.example.yaml config/my_coloc.yaml          # edit paths, sample sizes, thresholds
Rscript coloc_gwas_xqtl.R --config config/my_coloc.yaml --dataset eQTLs_UVA

# try any tested workflow on simulated data first, e.g.
Rscript tests/make_synthetic_inputs.R /tmp/coloc_test
Rscript coloc_gwas_xqtl.R --config /tmp/coloc_test/test_config.yaml --dataset SYN
```

**Dependencies by language**
- **R:** `yaml`, `data.table`, plus `coloc` (colocalization) or `TwoSampleMR` (MR) where used.
- **Python 3:** PyYAML.
- **Command-line tools:** PLINK 1.9/2.0, bcftools, REGENIE, Nextflow.

Each README lists exactly what its workflow needs.

## Practices applied throughout

- **One YAML per analysis.** The config-driven workflows have no hard-coded paths, and each config parameter is commented with its source ([config convention](config/README.md)). No credentials appear in configs. Study-specific scripts keep their original HPC paths.
- **Build, ID and allele checks before combining data.** Each config states one genome build (`BUILD`). Effect alleles are explicit. The coloc and MR harmonization steps remove strand-ambiguous and allele-mismatched SNPs.
- **QC counts are reported, not hidden.** Examples: SNPs dropped in harmonization, traits skipped for low overlap, lead-variant candidates missing from the LD reference, case and control counts.
- **Evidence is labelled.** Proximity, colocalization, SMR and MR are reported as separate evidence types, each with its limits. A nearby gene is never presented as the causal gene.
- **Established tools, pinned versions.** nf-core pipelines are run with `-r <version>`. The R workflows (coloc, MR) write `sessionInfo.txt`. The tool versions used or checked against (PLINK 1.9, SMR 1.3.1, REGENIE v4.1) are stated in the workflow READMEs.

## Provenance

The folder READMEs label each script with one of:

- **Qing Li:** written by Qing (Leah) Li.
- **Co-developed:** developed with members of [Dr. Xingyi Guo's lab](https://www.guoxlab.org/).
- **External:** third-party code, kept unchanged (for example `04_mendelian_randomization/External_Original/`).
- **Template / notes:** pipeline configs not run here, or methods notes.

## Related modules

- **TWAS/PWAS model building** (expression preprocessing, PEER, model training) is in [M2 · Bulk Transcriptomics](../M2_BulkTranscriptomics/TWAS/). M1 uses its outputs and doesn't repeat it.
- **QTL mapping with tensorQTL** is in [M2 · QTLs](../M2_BulkTranscriptomics/QTLs/).
- **SMR scripts, the protein–cancer lead-variant pipeline and drug prioritization** are in [M6](../M6_TherapeuticTargetsDrugs_EHR/).
