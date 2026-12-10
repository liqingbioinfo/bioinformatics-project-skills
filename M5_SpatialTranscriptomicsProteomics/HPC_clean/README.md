# M5 Spatial Transcriptomics: HPC version

Clean, cluster-ready copy of the project's spatial analyses (M1, M2, M3), plus teaching tutorials and the input data they read. Analysis code is unchanged apart from the path and output changes listed below.

## Layout

```
HPC_clean/
├── README.md, environment.yml, download_data.sh
├── pipelines/
│   ├── M1_preprocessing_integration/   notebooks, scripts, run_M1.sbatch
│   ├── M2_annotation_figures/          notebooks, scripts, run_M2.sbatch
│   ├── M3_spatial_validation/          GeoMx and CosMx scripts 18-31 and 47, run_M3.sbatch
│   └── upstream_non_spatial/           record: main-pipeline scripts 01-08 and 02
├── data/
│   ├── spatial_in/                     19 tables read by M3 and the tutorials (copied byte for byte)
│   └── reference_tables/               risk_genes_harmonized.csv, integrated_gene_priority.csv
└── tutorials/                          six teaching notebooks, README, headless runner
```

Batch results and figures go to `results/` and `figures/` inside `HPC_clean/`, created on the first run.

| Module | Notebook (cleaned) | Script (for batch runs) |
|---|---|---|
| M1 preprocessing & integration | `notebooks/01_visium_xenium_preprocessing.ipynb` (was `visium_xenium_g4x_preprocessing_tutorial`) | `scripts/01_visium_xenium_preprocessing.py` |
| | `notebooks/02_batch_correction_visium_scRNAseq.ipynb` | `scripts/02_batch_correction_visium_scRNAseq.py` |
| | `notebooks/03_integration_scRNAseq_visium.ipynb` | `scripts/03_integration_scRNAseq_visium.py` |
| M2 annotation & figures | `notebooks/01_celltype_annotation_geojson.ipynb` | `scripts/01_celltype_annotation_geojson.py` |
| | `notebooks/02_figure_development_scRNAseq_spatial.ipynb` | `scripts/02_figure_development_scRNAseq_spatial.py` |
| | `notebooks/03_transcriptomics_ai_demo.ipynb` (was `transcriptomics_ai_demo`) | `scripts/03_transcriptomics_ai_demo.py` |

Each module has a `run_M1.sbatch` or `run_M2.sbatch` that runs its scripts in order, under `pipelines/`.

## M3: spatial validation (GeoMx and CosMx)

Scripts 18–31 and 47 in `pipelines/M3_spatial_validation/`. By default they read `data/spatial_in/` and `data/reference_tables/`. See that folder's README for the input map, the pinned `requirements.txt` (Python 3.11), and which scripts were run.

## Setup (once, on a login node)

1. Create the environment: `conda env create -f environment.yml` (env name `spatial-hpc`).
2. Choose a data folder and download the public inputs:
   `export SPATIAL_DATA_DIR=/path/to/data && bash download_data.sh`
3. Copy the lab-specific inputs into that folder (see below).

## Running

Submit from inside the module folder, with the data variable exported:

    cd pipelines/M1_preprocessing_integration      # or pipelines/M2_annotation_figures
    export SPATIAL_DATA_DIR=/path/to/data
    mkdir -p logs                                  # SLURM needs this folder to exist before submission
    sbatch --export=ALL run_M1.sbatch              # or run_M2.sbatch

Results go to `results/M1` or `results/M2` inside `HPC_clean/`. Figures from the scripts go to `figures/` inside those result folders.
For interactive work, open the notebooks in Jupyter with `spatial-hpc` as the kernel.

## What changed from the originals

- Colab installs (`!uv pip install ...`, `!pip install ...`) are commented out. The packages come from `environment.yml`. The original command stays in the comment.
- Colab downloads (`!wget`, `!unzip`) are commented out and moved to `download_data.sh`.
- Hard-coded paths were replaced with `DATA_DIR` (input) and `OUT_DIR` (output), set from `SPATIAL_DATA_DIR` and `SPATIAL_OUT_DIR`. Originally they were `/mnt/Data/...`, `/mnt/storage/...` and files in the working directory.
- Outputs and execution counts were cleared. Colab-only metadata was removed. Every notebook uses a standard `python3` kernel. The G4X notebook used a kernel named `scvi-env`.
- Each `.py` script is a notebook converted to percent format (`# %%` marks each cell). It sets a non-display backend and saves figures to files, because compute nodes have no screen.
- Each script is a plain copy of its notebook, so the scripts and notebooks run the same analysis.

## Input data

| Needed by | Input | Source |
|---|---|---|
| M1 02 | `pancreas.h5ad` | `download_data.sh` |
| M2 01 | `cropped_sdata_v2.zarr/`, `Selection_1_coordinates.csv` | `download_data.sh` |
| M1 01 | Xenium Prime mouse brain outs folder `Xenium_Prime_Mouse_Brain_Coronal_FF_outs/` | Your lab data. Put it in `SPATIAL_DATA_DIR`. |
| M1 01 | `Desmoplasia_data/G4X_seg_instaseg/.../A01_WD112575.h5ad` | Your lab data. Put it under `SPATIAL_DATA_DIR`. Originally at `/mnt/storage/`. |
| M1 02, M1 03, M2 02, M2 03 | Visium sections (`V1_Breast_Cancer_*`, `V1_Human_Lymph_Node`) | Downloaded by squidpy on first use. Run once on a login node, since compute nodes may lack internet. |

## Not yet verified

- The environment has not been created or run on the cluster. `stlearn`, `tangram-sc` and `scanorama` pin older dependencies. If the solve fails, remove `stlearn` first, since only the G4X notebook imports it.
- The sbatch files still have placeholders: `YOUR_ACCOUNT`, `YOUR_PARTITION`, and the memory and time limits.
- `sc_env.yml` and `spatialanalysis.yml` were not copied. `sc_env.yml` pins Python 3.9 and conda build strings. `spatialanalysis.yml` includes a macOS-only package (`appnope`). Neither can be recreated on Linux as-is, so `environment.yml` replaces both.

## Tutorials

`tutorials/` holds six notebooks that teach the spatial analyses (GeoMx and CosMx) on the data in `data/spatial_in/`, with a README, a requirements file and a headless runner. See `tutorials/README.md`.

## Reference tables and the upstream record

- `data/reference_tables/`: `risk_genes_harmonized.csv` and `integrated_gene_priority.csv`, the TWAS-derived inputs for M3. They were supplied separately, not produced here.
- `pipelines/upstream_non_spatial/`: scripts 01–08 and 02 of the main pipeline, copied unchanged as a record. Scripts 01 and 08 produce the two reference tables above. They need TWAS inputs, which are not here.
