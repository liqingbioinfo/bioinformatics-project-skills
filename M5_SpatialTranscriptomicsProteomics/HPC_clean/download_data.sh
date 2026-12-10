#!/usr/bin/env bash
# Downloads the public inputs used by the M1 and M2 scripts.
# Run on a login node (needs internet). Usage:
#   export SPATIAL_DATA_DIR=/path/to/data
#   bash download_data.sh
# Not covered here: the Xenium Prime mouse brain outs and the G4X h5ad are lab data.
# Copy them into $SPATIAL_DATA_DIR yourself (see README).
set -euo pipefail
: "${SPATIAL_DATA_DIR:?Set SPATIAL_DATA_DIR first}"
mkdir -p "$SPATIAL_DATA_DIR"
cd "$SPATIAL_DATA_DIR"

# Pancreas multi-batch benchmark (M1 02_batch_correction)
[ -f pancreas.h5ad ] || wget -nc https://ndownloader.figshare.com/files/24539828 -O pancreas.h5ad

# Xenium workshop sample (M2 01_celltype_annotation)
[ -f cropped_sdata_v2.zarr.zip ] || wget -nc https://cf.10xgenomics.com/supp/xenium/analysis-workshop/cropped_sdata_v2.zarr.zip
[ -d cropped_sdata_v2.zarr ] || unzip -n cropped_sdata_v2.zarr.zip
[ -f Selection_1_coordinates.csv ] || wget -nc https://cf.10xgenomics.com/supp/xenium/analysis-workshop/Selection_1_coordinates.csv

echo "Done. Files in $SPATIAL_DATA_DIR:"
ls -1 "$SPATIAL_DATA_DIR"
