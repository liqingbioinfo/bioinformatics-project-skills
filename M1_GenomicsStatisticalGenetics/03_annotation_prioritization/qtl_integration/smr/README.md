# SMR + HEIDI

**Purpose.** Summary-data-based Mendelian randomization ([SMR](https://yanglab.westlake.edu.cn/software/smr/)) tests whether a GWAS association is consistent with acting through a molecular trait (a pQTL or eQTL target). The HEIDI test then asks whether the GWAS and QTL signals are better explained by two variants in linkage disequilibrium than by one shared variant.

**Where the code is.** The SMR scripts belong to the protein–cancer project and stay in **M6** so that they keep their numbered pipeline context. They are not copied here:
[`M6_TherapeuticTargetsDrugs_EHR/IPTW_EHR_local/lead_variants_proteins/`](../../../../M6_TherapeuticTargetsDrugs_EHR/IPTW_EHR_local/lead_variants_proteins/)

| Scripts (in M6) | Step |
| --- | --- |
| `5.0.*.smr.besd.*.sh` | Convert per-protein pQTL and eQTL summary lists to SMR's BESD format (`smr --eqtl-flist ... --make-besd`), per cancer and per pQTL source (deCODE meta, UKB-PPP) |
| `5.2.smr.pqtls.rs50k.gwas.*.sh` | GWAS × pQTL SMR at a named target variant (`--gwas-summary`, `--beqtl-summary`, `--target-snp`) with a 1000 Genomes EUR LD reference (`--bfile`) |
| `5.1.*.smr.pqtls.eqtls.sh` | Molecular-trait SMR between pQTLs and eQTLs (two `--beqtl-summary` inputs) |
| `5.SMR_META.ipynb`, `5.SMR_UKB.ipynb` | Result collation |

Provenance: Qing Li. The commands use SMR 1.3.1 with absolute paths from the earlier HPC project. They are not yet config-driven.

## Checks before reading SMR results

- **HEIDI runs by default.** The scripts don't pass `--heidi-off`. Report `p_HEIDI` alongside `p_SMR`. A common reading is that p_HEIDI ≥ 0.01 means HEIDI does not reject a single shared variant; that's not proof of one.
- **The LD reference must match the GWAS ancestry and the variant IDs/alleles.**
  - The `5.2` scripts point to an hg19 1000G EUR panel; the `5.1` scripts point to an hg38 panel.
  - SMR matches variants by ID, so mixing builds is safe only if the rsIDs and alleles agree.
  - Check the SMR log counts of variants matched and removed for allele mismatches.
- **`--target-snp` tests one chosen variant** (the GWAS index variant) instead of the top cis-QTL. State which mode was used.
- **Multiple testing.** Correct across all traits tested (the scripts don't apply a threshold), and report how many tests were run.

## Interpretation limits

SMR estimates the effect of the molecular trait on the outcome, using one variant as the instrument. It **can't distinguish** causality from horizontal pleiotropy, where one variant affects both traits independently. A significant SMR result with a non-rejected HEIDI is *consistent with* mediation. Weigh it with colocalization ([`../coloc_xqtl/`](../coloc_xqtl/)) and biological evidence.
