# Upstream non-spatial pipeline (record)

Scripts 01–08 and 02 of the main project pipeline, copied unchanged from the original `code/` folder. They are not spatial analyses.

- `01_parse_risk_genes.py` and `08_integration.py` produce `risk_genes_harmonized.csv` and `integrated_gene_priority.csv`. The M3 spatial scripts need both (see `../M3_spatial_validation/README.md`).
- `02_build_resources.py` builds shared resources. Scripts 03–08 read them and write results.

These scripts still use their original layout: they read TWAS inputs that are not in this folder, and they write to `results/` and `resources/` in the folder they are run from. They have not been adapted for the cluster. Run them only if you have the TWAS inputs.
