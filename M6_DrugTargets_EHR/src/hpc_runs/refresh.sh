#!/usr/bin/env bash
#SBATCH --job-name=drug_links
#SBATCH --output=drug_links-%j.out
#SBATCH --error=drug_links-%j.err
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
if [[ -d src ]]; then cd src; elif [[ -f ../drug_links.py ]]; then cd ..; fi
python -u drug_links.py "$@"

