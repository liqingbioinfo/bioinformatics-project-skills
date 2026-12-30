#!/bin/bash
#SBATCH --job-name=ChEMBL.nonIBD
#SBATCH --error=%x-%j.error
#SBATCH --output=%x-%j.out
#SBATCH --mem=60G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0


set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
if [[ -d src ]]; then cd src; fi
if [[ -d ../Chembl ]]; then cd ../Chembl; else cd Chembl; fi
python "../CHEMBL.nonIBD.py" "$@"
