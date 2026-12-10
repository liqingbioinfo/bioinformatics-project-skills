# Spatial transcriptomics tutorials

Six notebooks that teach the spatial analyses in this project, run on the tables in `data/spatial_in/`. They follow the logic of the M3 scripts (18–31, 47), but work on the exported data that is available here. They are for learning and checking results; the production pipeline is still `M3_spatial_validation/`.

**Source material:** the spatial scripts ported into `../pipelines/M3_spatial_validation/scripts/` (GeoMx differential expression, CosMx composition, pseudobulk and gene tests) and the exported tables in `../data/spatial_in/`. Non-spatial code (drug, TWAS, CRISPR, siRNA, pathway, report, and the JavaScript files) is not included.

## Notebooks (run in this order)

| Notebook | Question it answers | Data | Related M3 scripts |
|---|---|---|---|
| `T01_geomx_data_and_qc.ipynb` | What is in the GeoMx annotation, expression matrix and QC tables, and what checks come first? | `exp2_annot_Metadata`, `geomx_expr_exp2`, `exp2_annot_SegmentProperties` | 18, 19 |
| `T02_geomx_differential_expression.ipynb` | How do region transitions change epithelium (PanCK+) and stroma (PanCK-)? | `de_exp2_epi`, `de_exp2_str`, CosMx plot gene lists | 19 |
| `T03_geomx_replication_exp1_vs_exp2.ipynb` | Do exp1 results replicate in exp2, more often than chance? | `de_exp1`, `de_exp2_epi`, `de_exp2_str` | 19, 26 |
| `T04_cosmx_composition_and_stage_trends.ipynb` | Does cell-type composition or niche composition change across intramucosal, T1 sm1 and T1 sm3? | `cosmx_composition`, `cosmx_composition_niche` | 21 |
| `T05_cosmx_pseudobulk_gene_expression.ipynb` | Within each cell type, does a gene trend along the stages, or differ between carcinoma and normal epithelium in the same patient? | `cx_pseudobulk` | 25, 26, 30 |
| `T06_cosmx_spatial_maps.ipynb` | Where are cell types, niches and genes in the tissue? | `cosmx_cells`, `cx_plot_cells3.npz` | 30 |

## How to run

```bash
export SPATIAL_IN_DIR=/path/to/spatial_in        # optional; default ../data/spatial_in
export SPATIAL_OUT_DIR=/path/to/results          # optional, default ./results
jupyter lab T01_geomx_data_and_qc.ipynb          # interactive
bash run_tutorials.sh                            # headless, all six, writes executed copies
```

Figures are saved to `$SPATIAL_OUT_DIR/tutorials/`. The notebooks are delivered with outputs cleared. `run_tutorials.sh` writes executed copies and logs to `$SPATIAL_OUT_DIR/tutorials_executed/`.

Environment: `tutorials_requirements.txt` (Python 3.11). The notebooks use only pandas, numpy, scipy and matplotlib. Scanpy and squidpy are not needed here.

## Data facts (checked on the files)

- **GeoMx, experiment 2:** 287 segments (144 PanCK+, 141 PanCK-) from 10 patients. The expression matrix has 1,772 genes: 272 risk genes and 1,500 background genes. The annotation has 288 rows, and T01 counts 285 rows with both a segment and a region label.
- **QC flags:** in the SegmentProperties table, 254 rows are PASS and 31 carry a flag, mostly "Low Negative Probe Count".
- **GeoMx DE tables:** `de_exp2_*` have 18,441 genes per compartment across six transitions. `de_exp1` has 21,372 rows across both compartments and six transitions. All values are rounded exports.
- **CosMx:** 1,257,627 cells from 11 patients (3 `im`, 5 `T1.sm1`, 3 `T1.sm3`). Each patient has one stage. There are 24 cell types. Niche labels exist for 707,515 cells (56%).
- **CosMx pseudobulk:** 29,887 rows, 121 genes.

## Results to expect with the default settings

These are the outputs from executing all six notebooks on this data (10 Dec 2026, Python 3.11.18, pandas 3.1.2). Use them to check your own run.

- **T02:** the number of FDR < 0.05 tests in PanCK+ ranges from 400 (`ADE->INV`) to 7,892 (`NOR->CORE`).
- **T03:** exp1 and exp2 share 20,748 tests. Spearman correlation of log2FC is 0.65 across shared tests, and sign agreement is 74%. Among the 3,823 shared tests that are significant in exp1, 92% have the same direction in exp2. The sign-flip null has mean 0.50, and the reported p-value is at the floor of 10,000 permutations (p < 1e-4).
- **T04:** in the cell-type composition, the strongest trends are for `trophocyte-like CAF` (rho 0.93) and `MMP CAF`. Each patient belongs to one stage, so these tests have 3 to 5 patients per stage.
- **T05:** 2,662 cell-type and gene trend tests, and none reach FDR < 0.05. The paired carcinoma vs normal test uses 7 patients, so the smallest possible p-value is 0.0156, and no gene reaches FDR < 0.05 (smallest FDR 0.13).

## Limitations

- **No per-cell CosMx expression.** The per-cell expression sits in a Seurat `.rds` file that is not in `data/spatial_in/`. T05 uses pseudobulk values, and T06 uses the plot subsets in `cx_plot_cells*.npz` (8 and 12 genes each).
- **QC flags are not applied.** T01 shows the flags, but the tables are used as delivered, as in the M3 scripts. Decide on exclusions before any publication analysis.
- **Niche analysis covers labelled cells only.** About 44% of cells have no niche label, mostly stromal types (95% of `myofibroblast.2` and 96% of `telocyte-like CAF`). Niche results describe the labelled, mostly epithelial and immune cells.
- **Small cohorts.** With 3 to 5 patients per stage, trend tests can reach high correlations by chance. Treat them as hypotheses for a larger cohort.
- **Replication tests are not independent.** The same genes appear across transitions and compartments, so the sign-flip p-value is approximate.
- **Rounded exports.** The DE tables round log2FC to 4 decimal places and p and FDR to 5 significant figures. Sign agreement is 99.99% against the unrounded table.
- **No squidpy spatial statistics.** Neighbourhood enrichment, Moran's I, Ripley's K, co-occurrence and spatial domains are not in these tutorials or in the source scripts.
- **Scripts not covered here.** The M3 scripts that need real input data (19, 24, 25, 29 and the REF tables) cannot be run from this folder, and the tutorials do not depend on them.
