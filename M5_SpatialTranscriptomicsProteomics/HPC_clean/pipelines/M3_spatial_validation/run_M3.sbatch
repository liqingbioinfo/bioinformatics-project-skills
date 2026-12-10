#!/bin/bash
# Submit from inside pipelines/M3_spatial_validation/:   sbatch --export=ALL run_M3.sbatch
# Before submitting, export SPATIAL_IN_DIR and REF_DIR (see README).
#SBATCH --job-name=M3_spatial
#SBATCH --account=YOUR_ACCOUNT        # set to your allocation
#SBATCH --partition=YOUR_PARTITION    # set to your partition
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G                     # adjust to the data size
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out

# No -e: one failing script (30 and 47 check specific genes) should not stop the rest.
set -uo pipefail
cd "${SLURM_SUBMIT_DIR}"

# Activate the environment built from requirements.txt, e.g.
# source ~/venv_m3/bin/activate

export PYTHONDONTWRITEBYTECODE=1
: "${SPATIAL_IN_DIR:?Set SPATIAL_IN_DIR to the spatial_in folder before submitting}"
: "${REF_DIR:?Set REF_DIR to the folder with risk_genes_harmonized.csv and integrated_gene_priority.csv}"
export SPATIAL_RES_DIR="${SPATIAL_RES_DIR:-$PWD/../../results/M3}"
export SPATIAL_FIG_DIR="${SPATIAL_FIG_DIR:-$PWD/../../figures/M3}"
mkdir -p logs "$SPATIAL_RES_DIR" "$SPATIAL_FIG_DIR"

# Dependency order: 20 -> 21 -> 22; 23 needs 20; 26 needs 23; 27 needs 23 and 26; 28 needs 27; 31 needs 20, 23, 26.
failed=()
for s in 20_spatial_de 21_cosmx_composition 22_spatial_figures 23_validated_set \
         26_cosmx_gene_tests 27_validated_priority 28_validated_figures 31_summary_statistics \
         30_cosmx_gene_panels 47_cosmx_requested_genes; do
  echo "== $s"
  python "scripts/$s.py" > "logs/$s.log" 2>&1 || failed+=("$s")
done
echo "Failed: ${failed[*]:-none}"
[ ${#failed[@]} -eq 0 ]
