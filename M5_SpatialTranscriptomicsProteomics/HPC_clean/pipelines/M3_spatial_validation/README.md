# M3: spatial validation (GeoMx and CosMx)

Scripts 18–31 and 47, adapted for the cluster from the original project's code folder. That folder has been removed, so these copies are the record. Analysis logic is unchanged. The changes are:

- All paths come from `scripts/config.py`, which reads environment variables (see Setup).
- Scripts that read `results/` now read it from `RES_DIR`, or from `REF_DIR` for the two upstream TWAS tables.
- Hard-coded `~/mnt/AI-gene-drug/...` and `/mnt/user-data/...` paths are gone. Scripts 19 and 25 now stop with a clear message if their input folder is missing.
- Scripts write nothing on import. Output folders are created by the script that writes to them.

## What is in `data/spatial_in/` and what is not

| Needed by | Input | Status |
|---|---|---|
| 20, 22, 26, 31, 47 | `de_exp1`, `de_exp2_epi`, `de_exp2_str` (`.tsv.gz`) | in `data/spatial_in/` |
| 21 | `cosmx_composition*.tsv`, `cosmx_cells.tsv.gz` | in `data/spatial_in/` |
| 22 | `geomx_expr_exp2.tsv.gz`, `exp2_annot_Metadata.tsv`, `exp2_annot_SegmentProperties.tsv` | in `data/spatial_in/` |
| 26, 31, 47 | `cx_pseudobulk.csv.gz` | in `data/spatial_in/` |
| 28, 30, 47 | `cx_plot_cells.npz`, `cx_plot_cells2.npz`, `cx_plot_cells3.npz`, `cx_panel_genes.txt` | in `data/spatial_in/` |
| 20, 21, 23, 31 | `risk_genes_harmonized.csv` | in `data/reference_tables/` (default `REF_DIR`). Produced by `../upstream_non_spatial/01_parse_risk_genes.py`. |
| 27, 28 | `integrated_gene_priority.csv` | in `data/reference_tables/` (default `REF_DIR`). Produced by `../upstream_non_spatial/08_integration.py`. |

The scripts in this module write to `RES_DIR`. Scripts 20–31 and 47 read the files above and the tables that earlier scripts in the same module wrote.

**Required columns in `risk_genes_harmonized.csv`** (inferred from the code, since the real file is not here): `gene`, `cell_type`, `tissue`, `z_best`, `p_best`, `direction`, `abs_z`. Script 20 derives `twas_direction` from the sign of `z_best`.

**Required columns in `integrated_gene_priority.csv`**: `gene`, `ko_impact`, `tier` (values like `T1`, `T2`), `n_drugbank_drugs`, `matched_approved_drugs`, `tractability_z`. Script 27 also selects `degree_ppi` into its output table.

Without the two `REF_DIR` files nothing in the chain runs: 20 needs the risk genes, and every later script depends on 20 or 23.

## Setup

1. Create the environment on a login node (Python 3.11):
   `python3.11 -m venv ~/venv_m3 && ~/venv_m3/bin/pip install -r requirements.txt`
   Pinned versions: pandas 3.1.2, numpy 2.4.6, scipy 1.17.1, matplotlib 3.11.2.
2. Export the locations:
   ```
   export SPATIAL_IN_DIR=/path/to/spatial_in
   export REF_DIR=/path/to/folder/with/risk_genes_harmonized.csv_and_integrated_gene_priority.csv   # default: ../../data/reference_tables
   export SPATIAL_RES_DIR=/path/to/results/M3     # optional
   export SPATIAL_FIG_DIR=/path/to/figures/M3     # optional
   ```
3. Submit: `cd M3_spatial_validation && mkdir -p logs && sbatch --export=ALL run_M3.sbatch`

`run_M3.sbatch` runs scripts 20, 21, 22, 23, 26, 27, 28, 31, 30 and 47 in dependency order. A failure in one script does not stop the others; the job reports which ones failed.

## Status of each script

Run on the real data, on Python 3.11 with the pinned versions. The inputs were `data/spatial_in/` and `data/reference_tables/` in this folder, and outputs went to a scratch folder. All ten scripts in `run_M3.sbatch` ran to completion (exit code 0), and their logs contain no errors. They wrote 16 figures and 26 result files. Those outputs were not kept in this folder, so re-run the job to regenerate them.

| Script | Status on real data | Notes |
|---|---|---|
| 20 spatial DE | runs | the direction-concordance tests are in its log |
| 21 CosMx composition | runs | |
| 22 spatial figures | runs | |
| 23 validated set | runs | |
| 26 CosMx gene tests | runs | |
| 27 validated priority | runs | |
| 28 validated figures | runs | |
| 31 summary statistics | runs | |
| 30 CosMx gene panels | runs | its FDR-significance check passes on this data. The check is still hard-coded to these results. |
| 47 CosMx requested genes | runs | the eight requested genes are present |

**Not run here**, by choice or because the input is missing:

| Script | Why |
|---|---|
| 18 discover archives | needs the raw GeoMx archive. It exits cleanly if no archive is found |
| 19 GeoMx extract | needs the Zenodo GeoMx archive. Stops with a clear message if it is missing |
| 24 RDS reader, 25 CosMx per-cell, 29 CosMx plot extract | need the 2.1 GB CosMx Seurat `.rds`. Out of scope for this folder, so they are not in `run_M3.sbatch` |

## Gaps to know about

- **Undocumented step: `de_exp*.tsv.gz`.** No script in the original code folder wrote these. They match `geomx_DE_compact.tsv` (script 19 output) with 4 decimal places for `log2FC` and 5 significant figures for `p` and `FDR`. Sign agreement is 99.99%. The files are already in `data/spatial_in/`, so the run does not need this step.
- **Undocumented step: `geomx_expr_exp2.tsv.gz`.** Script 19 writes `geomx_expr_exp2.tsv`. The gzipped copy in `data/spatial_in/` has the same contents after decompression. Use `gzip -k` to recreate it.
- **Folder mismatch between 18 and 19.** Script 18 extracts the archive to `<work>/Nanostring_GeoMx`, but script 19 expects `<work>/GeoMx/Nanostring_GeoMx`. Move or link the folder by hand.
- **Script 19 writes `.tsv`, and scripts 22 and 47 read `.tsv.gz`.** This is the same gap as above. Compress by hand.
- **Raw-data steps are not in this run.** Scripts 18, 19, 24, 25 and 29 produce inputs that already exist in `data/spatial_in/` (19 → GeoMx files, 24/25 → CosMx pseudobulk and plot files). They only need to be re-run to regenerate those files, which requires the raw Zenodo archive and the Seurat `.rds`. Neither is in the folder.
- **`18_spatial_discover.py` searches your home folder by default** when it is given no arguments. Pass a folder explicitly on the cluster.
- **Pandas 3** changed some defaults. None of the tested scripts failed because of it, but the real-data run above passed without errors.
