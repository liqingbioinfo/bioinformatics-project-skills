# M1 configuration convention

Each runnable M1 workflow reads **one YAML file per analysis**. The example configs live next to the workflow in its `config/` folder: copy one, edit the copy, and pass it to the script. The scripts contain no hard-coded paths.

The style follows `config_crc_protein_gtex.yaml` from the `PWAS_SpatialPro_CRC` project:

| Rule | Example |
| --- | --- |
| UPPER-CASE section keys, lower_snake_case keys inside a section | `GWAS:` → `sample_size:` |
| Genome build stated at the top and kept consistent across inputs | `BUILD: hg38` |
| Chromosome lists explicit | `CHROMS: [1, 2, ..., 22]` |
| Per-chromosome or per-cell paths use templates the script fills in | `chr{chrom}.pvar`, `{cell}/...parquet` |
| Every analysis parameter is a named key with a comment saying where its value came from | `min_overlap_snps: 50  # from original script` |
| Decisions that need review are written as comments in the config, not left implicit | `# Used only to label the output file ...` |

**Placeholders.** The example configs in this repository use `/path/to/...` for paths. Values marked "from original" are the settings used in the original analyses. They are a record of what was done, not recommendations for new data.

**Secrets.** Configs never contain passwords, tokens or API keys. Imputation-server and dbGaP credentials stay outside the repository. Keep local copies of configs (for example `*.local.yaml`) out of version control if they reveal restricted file locations.

**nf-core exception.** nf-core/sarek `-params-file` YAMLs must use sarek's own flat, lower-case parameter names, so they don't use the section style. They're labelled `*.params.yaml`.

## Reading configs from bash

[`yaml_get.py`](yaml_get.py) prints one value, or one list item per line. It exits with an error when a key is missing, so a typo stops the run instead of producing an empty path:

```bash
python3 config/yaml_get.py my_config.yaml CLUMP.r2              # -> 0.6
python3 config/yaml_get.py my_config.yaml CHROMS                # -> 1\n2\n...
python3 config/yaml_get.py my_config.yaml CLUMP.p2 --default 0.01
```

Requires Python 3 and PyYAML. The R workflows read YAML with the `yaml` package.

## Configs in M1

| Workflow | Example config |
| --- | --- |
| Germline variant calling (nf-core/sarek) | [`01_variant_calling/config/sarek_germline.params.yaml`](../01_variant_calling/config/sarek_germline.params.yaml) |
| Somatic tumor–normal calling (nf-core/sarek) | [`01_variant_calling/config/sarek_somatic_pair.params.yaml`](../01_variant_calling/config/sarek_somatic_pair.params.yaml) |
| VEP + gnomAD annotation (nf-core/sarek) | [`03_annotation_prioritization/variant_annotation/config/sarek_annotate.params.yaml`](../03_annotation_prioritization/variant_annotation/config/sarek_annotate.params.yaml) |
| Proximity gene links | [`03_annotation_prioritization/proximity_gene_links/config/proximity_genes.example.yaml`](../03_annotation_prioritization/proximity_gene_links/config/proximity_genes.example.yaml) |
| GWAS × xQTL colocalization | [`03_annotation_prioritization/qtl_integration/coloc_xqtl/config/coloc_gwas_xqtl.example.yaml`](../03_annotation_prioritization/qtl_integration/coloc_xqtl/config/coloc_gwas_xqtl.example.yaml) |
| Two-sample Mendelian randomization | [`04_mendelian_randomization/config/mr.example.yaml`](../04_mendelian_randomization/config/mr.example.yaml) |
| REGENIE case-control GWAS | [`02_gwas_statistical_genetics/association/regenie/config/regenie_gwas.example.yaml`](../02_gwas_statistical_genetics/association/regenie/config/regenie_gwas.example.yaml) |
| Imputed-genotype QC | [`02_gwas_statistical_genetics/genotype_qc_imputation/config/genotype_qc.example.yaml`](../02_gwas_statistical_genetics/genotype_qc_imputation/config/genotype_qc.example.yaml) |
| LD clumping | [`02_gwas_statistical_genetics/ld_clumping/config/ld_clumping.example.yaml`](../02_gwas_statistical_genetics/ld_clumping/config/ld_clumping.example.yaml) |
