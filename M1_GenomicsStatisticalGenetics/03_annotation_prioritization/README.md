# Part 3 · Variant annotation and gene prioritization

**Purpose.** Move from an associated variant to a short, defensible list of candidate genes, while keeping each type of evidence separate and labelled.

```
lead variants (Part 2) ─┬─> variant_annotation/       what the variant is: consequence, population frequency
                        ├─> proximity_gene_links/     which genes are nearby          [positional evidence only]
                        ├─> qtl_integration/          which molecular trait shares the signal
                        │     coloc_xqtl/ · coloc_pqtl/  shared causal variant? (Bayesian colocalization)
                        │     smr/                       effect consistent with mediation? (SMR + HEIDI)
                        │     → Part 4 (../04_mendelian_randomization/): causal estimate under IV assumptions
                        └─> gene_evidence_databases/  gene-level context (DepMap dependency, reported genes)
```

| Evidence | What it supports | What it does **not** show |
| --- | --- | --- |
| Consequence (VEP) | Predicted effect on transcript or protein for coding and splice variants | Function of non-coding GWAS variants, which are most of them |
| Population frequency (gnomAD) | Whether a variant is rare or common, ancestry-specific frequencies | Pathogenicity or causality |
| Proximity (window) | Genes physically near the variant | Regulation. The nearest gene is often not the target |
| Colocalization (coloc) | Posterior probability that GWAS and QTL share one causal variant (H4) vs. distinct variants (H3) | Direction of effect or causality. Under the single-causal-variant assumption, several signals in a region can produce a misleading H3 |
| SMR + HEIDI | Association consistent with the trait acting through the molecular phenotype. HEIDI tests whether linkage alone explains it | Can't separate causality from pleiotropy. Needs an LD reference matching the GWAS |
| Mendelian randomization | A causal-effect estimate, if the IV assumptions hold | Pleiotropy-free causality. Sensitivity analyses (Q, Egger, weighted median) have low power with few instruments |

**Interpretation rule used in this module.** A gene is called "prioritized" only when at least one non-positional line of evidence supports it (colocalization, SMR or MR), and the result table names the evidence type next to the gene.

## Contents

| Folder | Status | Provenance |
| --- | --- | --- |
| [`variant_annotation/`](variant_annotation/) | Template (nf-core/sarek VEP + gnomAD). Not run here | New config; tools are external |
| [`proximity_gene_links/`](proximity_gene_links/) | `proximity_genes.R` is config-driven and tested on synthetic data. `ProximalDistal.sh` is a study-specific script | `proximity_genes.R`: Qing Li (2026-12, from her earlier functions). `ProximalDistal.sh`: co-developed (Guo lab) |
| [`qtl_integration/`](qtl_integration/) | coloc xQTL and MR are config-driven and tested on synthetic data. SMR and pQTL coloc scripts are study-specific | See the README in that folder |
| [`gene_evidence_databases/`](gene_evidence_databases/) | Utility functions with study-specific paths | Qing Li |

TWAS and expression-model building are **not** repeated here. They live in [M2 · Bulk Transcriptomics](../../M2_BulkTranscriptomics/TWAS/), and molecular QTL mapping (tensorQTL) is in [M2 · QTLs](../../M2_BulkTranscriptomics/QTLs/). This module consumes the QTL summary statistics they produce.
