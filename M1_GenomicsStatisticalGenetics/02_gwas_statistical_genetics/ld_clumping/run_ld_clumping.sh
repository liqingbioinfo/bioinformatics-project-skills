#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# LD clumping of GWAS summary statistics against an ancestry-matched reference panel (PLINK 1.9).
#
# Usage:
#   bash run_ld_clumping.sh config/ld_clumping.example.yaml
#   sbatch --mem=40G --time=24:00:00 run_ld_clumping.sh config/ld_clumping.example.yaml   # on Slurm
#
# Provenance: generalizes the six near-identical SLURM scripts in
# ../meta_analysis/ibd_metal_pipeline/src_clean/LD_clump_{meta,known_snp}/ (co-developed IBD pipeline;
# kept unchanged). Their logic is preserved: per chromosome, exclude reference variants with
# duplicated IDs, run plink --clump with the configured p1/r2/kb, then concatenate the per-chromosome
# .clumped files. The six scripts differed only in reference ancestry, input files and output directory.
#
# Added in 2026-12 (Qing Li): YAML configuration; fail-fast checks for missing inputs; a QC table
# counting index-candidate variants (P < p1) absent from the whole reference panel. PLINK's own
# per-chromosome warnings can't give this number: each run sees the genome-wide GWAS file, so
# variants on other chromosomes are also reported as "missing".
# Validation status: run with PLINK 1.9 on a simulated 2-chromosome panel (expected index variants
# recovered, QC count correct); not yet run on real GWAS data.
# -----------------------------------------------------------------------------
set -euo pipefail

CONFIG="${1:?Usage: bash run_ld_clumping.sh <config.yaml>}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
YAML_GET="${YAML_GET:-$HERE/../../config/yaml_get.py}"
cfg() { python3 "$YAML_GET" "$CONFIG" "$@"; }

PLINK="$(cfg SOFTWARE.plink)"
REF_TEMPLATE="$(cfg REFERENCE_PANEL.bfile_template)"
GWAS_DIR="$(cfg INPUT.gwas_dir)"
mapfile -t GWAS_FILES < <(cfg INPUT.gwas_files)
mapfile -t CHROMS < <(cfg CHROMS)
SNP_FIELD="$(cfg INPUT.snp_field --default SNP)"
P_FIELD="$(cfg INPUT.p_field --default P)"
P1="$(cfg CLUMP.p1)"
P2="$(cfg CLUMP.p2 --default 0.01)"
R2="$(cfg CLUMP.r2)"
KB="$(cfg CLUMP.kb)"
OUT_DIR="$(cfg OUTPUT.dir)"
mkdir -p "$OUT_DIR/exclude"

command -v "$PLINK" >/dev/null 2>&1 || { echo "PLINK not found: $PLINK" >&2; exit 1; }
for chr in "${CHROMS[@]}"; do
  bim="${REF_TEMPLATE//\{chrom\}/$chr}.bim"
  [[ -s "$bim" ]] || { echo "Missing reference panel file: $bim" >&2; exit 1; }
done

# Reference IDs that appear more than once are excluded (as in the original scripts).
for chr in "${CHROMS[@]}"; do
  bfile="${REF_TEMPLATE//\{chrom\}/$chr}"
  awk '{ if (seen[$2]++) print $2 }' "$bfile.bim" > "$OUT_DIR/exclude/duplicate_ids_chr${chr}.txt"
done

QC="$OUT_DIR/clumping_input_qc.tsv"
printf "gwas_file\tn_variants_p_below_p1\tn_absent_or_duplicated_in_reference\n" > "$QC"

for gwas_file in "${GWAS_FILES[@]}"; do
  gwas="$GWAS_DIR/$gwas_file"
  [[ -s "$gwas" ]] || { echo "Missing GWAS file: $gwas" >&2; exit 1; }
  base="$(basename "$gwas_file" .txt)"

  for chr in "${CHROMS[@]}"; do
    bfile="${REF_TEMPLATE//\{chrom\}/$chr}"
    "$PLINK" --bfile "$bfile" \
      --clump "$gwas" \
      --clump-snp-field "$SNP_FIELD" \
      --clump-field "$P_FIELD" \
      --clump-p1 "$P1" --clump-p2 "$P2" \
      --clump-r2 "$R2" \
      --clump-kb "$KB" \
      --keep-allele-order \
      --exclude "$OUT_DIR/exclude/duplicate_ids_chr${chr}.txt" \
      --out "$OUT_DIR/${base}_chr${chr}_clumped" > /dev/null || true   # details in the .log; PLINK exits non-zero when a chromosome has no significant variants
  done

  # Combine per-chromosome results (same as the original scripts).
  shopt -s nullglob
  parts=("$OUT_DIR/${base}_chr"*"_clumped.clumped")
  shopt -u nullglob
  if (( ${#parts[@]} > 0 )); then
    cat "${parts[@]}" > "$OUT_DIR/${base}_all_clumped.clumped"
  else
    echo "No clumps formed for $gwas_file" >&2
  fi

  # QC: index candidates (P < p1) that are absent from the reference panel, or excluded because their
  # reference ID is duplicated, cannot be clumped and are dropped by PLINK with only a warning.
  for chr in "${CHROMS[@]}"; do cut -f2 "${REF_TEMPLATE//\{chrom\}/$chr}.bim"; done |
    awk -v sf="$SNP_FIELD" -v pf="$P_FIELD" -v p1="$P1" -v f="$gwas_file" '
      NR == FNR { ref[$1]++; next }
      FNR == 1  { for (i = 1; i <= NF; i++) { if ($i == sf) s = i; if ($i == pf) p = i }; next }
      ($p + 0) < (p1 + 0) { n++; if (ref[$s] != 1) miss++ }
      END { printf "%s\t%d\t%d\n", f, n, miss }' - "$gwas" >> "$QC"
done

echo "Done. Clumped results and $QC are in $OUT_DIR"
