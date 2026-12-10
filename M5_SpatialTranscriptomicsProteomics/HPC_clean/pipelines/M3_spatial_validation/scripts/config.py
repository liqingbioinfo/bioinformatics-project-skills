"""Paths for the M3 spatial validation scripts.

Set these as environment variables before running (see README). The default input folder
is HPC_clean/data/spatial_in; the other defaults are relative to the directory the script is started from.
"""
import os
from pathlib import Path


def _dir(var, default):
    return Path(os.environ.get(var, default)).expanduser()


# Project inputs: HPC_clean/data/spatial_in/ (de_exp*, cosmx_*, cx_*, geomx_expr_*, annotations)
IN_DIR = _dir("SPATIAL_IN_DIR", Path(__file__).resolve().parents[3] / "data" / "spatial_in")

# Upstream TWAS outputs, in HPC_clean/data/reference_tables/ (scripts are in upstream_non_spatial/):
#   risk_genes_harmonized.csv      (from upstream_non_spatial/01_parse_risk_genes.py)
#   integrated_gene_priority.csv   (from upstream_non_spatial/08_integration.py)
REF_DIR = _dir("REF_DIR", Path(__file__).resolve().parents[3] / "data" / "reference_tables")

# Everything these scripts write (intermediate tables, JSON summaries)
RES_DIR = _dir("SPATIAL_RES_DIR", "results")
FIG_DIR = _dir("SPATIAL_FIG_DIR", "figures")

# Raw CosMx extraction folder used by scripts 24, 25 and 29 (needs the Seurat .rds)
CX_RAW_DIR = _dir("CX_RAW_DIR", "cx_raw")

# Raw GeoMx archive folder used by scripts 18 and 19 (Zenodo download)
GEOMX_WORK_DIR = _dir("GEOMX_WORK_DIR", "spatial_work")

# Output folders are created by the scripts that write to them (not on import).
