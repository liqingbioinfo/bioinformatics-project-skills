#!/bin/bash
# Submit from inside pipelines/M1_preprocessing_integration/ folder:  sbatch --export=ALL run_M1.sbatch
# Before submitting, export SPATIAL_DATA_DIR (and optionally SPATIAL_OUT_DIR).
#SBATCH --job-name=M1_spatial
#SBATCH --account=YOUR_ACCOUNT        # set to your allocation
#SBATCH --partition=YOUR_PARTITION    # set to your partition
#SBATCH --cpus-per-task=8             # adjust to the data size
#SBATCH --mem=64G                     # adjust to the data size
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

# Load your conda or mamba module here if ACCRE requires it, then activate the env
# created from ../../environment.yml (env name: spatial-hpc).
# conda activate spatial-hpc

: "${SPATIAL_DATA_DIR:?Set SPATIAL_DATA_DIR before submitting (see README)}"
export SPATIAL_OUT_DIR="${SPATIAL_OUT_DIR:-$PWD/../../results/M1}"
mkdir -p "$SPATIAL_OUT_DIR" logs

python "scripts/01_visium_xenium_preprocessing.py"
python "scripts/02_batch_correction_visium_scRNAseq.py"
python "scripts/03_integration_scRNAseq_visium.py"
