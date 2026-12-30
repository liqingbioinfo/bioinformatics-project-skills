#!/usr/bin/env bash
#SBATCH --job-name=download_drugs
#SBATCH --output=download_drugs-%j.out
#SBATCH --error=download_drugs-%j.err
#SBATCH --mem=4G
#SBATCH --cpus-per-task=2
#SBATCH --time=24:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
if [[ -d src ]]; then cd src; elif [[ -f ../drug_links.py ]]; then cd ..; fi
python -u download_opentargets.py
python -u download_chembl37.py

