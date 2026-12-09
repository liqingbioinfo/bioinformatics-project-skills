#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Case-control GWAS of a large WGS cohort with REGENIE (whole-genome regression, then Firth tests).
#
# Usage:
#   bash run_regenie_gwas.sh config/regenie_gwas.example.yaml                  # all steps
#   bash run_regenie_gwas.sh config/regenie_gwas.example.yaml step2 summary    # selected steps
# Steps (in order): check step1_variants step1 step2_variants step2 summary
#
# Provenance: Qing (Leah) Li, 2026-12. Turns her REGENIE protocol notes (step-1 QC, LD pruning,
# variant budget, step-1/step-2 commands, covariates) into one configuration-driven script.
# Option names were checked against the REGENIE v4.1 source (Regenie.cpp).
# Validation status: bash -n, plus a dry run with stub plink2/regenie binaries that checks the
# generated commands, the phenotype checks and the summary step. REGENIE itself was not run here.
# -----------------------------------------------------------------------------
set -euo pipefail

CONFIG="${1:?Usage: bash run_regenie_gwas.sh <config.yaml> [step ...]}"; shift
STEPS=("$@"); [[ ${#STEPS[@]} -eq 0 ]] && STEPS=(check step1_variants step1 step2_variants step2 summary)
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
YAML_GET="${YAML_GET:-$HERE/../../../config/yaml_get.py}"
cfg() { python3 "$YAML_GET" "$CONFIG" "$@"; }
csv() { cfg "$1" | paste -sd, -; }                 # YAML list -> comma-separated
has_step() { local s; for s in "${STEPS[@]}"; do [[ $s == "$1" ]] && return 0; done; return 1; }

PLINK2="$(cfg SOFTWARE.plink2)"; REGENIE="$(cfg SOFTWARE.regenie)"
THREADS="$(cfg SOFTWARE.threads --default 4)"; PAR="$(cfg SOFTWARE.parallel_chroms --default 1)"
mapfile -t CHROMS < <(cfg CHROMS)
PFILE="$(cfg GENOTYPES.pfile_template)"; KEEP="$(cfg GENOTYPES.keep_samples --default none)"
PHENO="$(cfg PHENOTYPE.file)"; PHENO_COLS="$(csv PHENOTYPE.columns)"; MIN_CASES="$(cfg PHENOTYPE.min_cases --default 100)"
COVAR="$(cfg COVARIATES.file)"; COVAR_COLS="$(csv COVARIATES.columns)"; CAT_COLS="$(cfg COVARIATES.categorical --default "" | paste -sd, -)"
OUT="$(cfg OUTPUT.dir)"; PREFIX="$(cfg OUTPUT.prefix)"
mkdir -p "$OUT"/{step1_variants,step1,step2_variants,step2,logs}
keep_args=(); [[ $KEEP != none ]] && keep_args=(--keep "$KEEP")
cat_args=(); [[ -n $CAT_COLS ]] && cat_args=(--catCovarList "$CAT_COLS")

# ---- check: phenotype/covariate files are in the format REGENIE expects -------------------------
if has_step check; then
  python3 - "$PHENO" "$PHENO_COLS" "$MIN_CASES" "$COVAR" "$COVAR_COLS" <<'PY'
import sys
pheno, cols, min_cases, covar, ccols = sys.argv[1], sys.argv[2].split(","), int(sys.argv[3]), sys.argv[4], sys.argv[5].split(",")
def read(path):
    with open(path) as fh:
        rows = [line.split() for line in fh if line.strip()]
    return rows[0], rows[1:]
h, rows = read(pheno)
if h[:2] != ["FID", "IID"]: sys.exit(f"{pheno}: header must start with FID IID (found {h[:2]})")
for c in cols:
    if c not in h: sys.exit(f"{pheno}: trait column '{c}' not found")
    v = [r[h.index(c)] for r in rows]
    bad = sorted(set(v) - {"0", "1", "NA"})
    if bad: sys.exit(f"{c}: values must be 0 (control), 1 (case) or NA; found {bad[:5]}")
    n1, n0, nna = v.count("1"), v.count("0"), v.count("NA")
    print(f"[check] {c}: cases={n1} controls={n0} missing={nna} case_fraction={n1/max(n0+n1,1):.4f}")
    if n1 < min_cases: sys.exit(f"{c}: only {n1} cases (< min_cases {min_cases})")
ch, crows = read(covar)
if ch[:2] != ["FID", "IID"]: sys.exit(f"{covar}: header must start with FID IID")
miss = [c for c in ccols if c not in ch]
if miss: sys.exit(f"{covar}: covariates not found: {miss}")
ids = {(r[0], r[1]) for r in rows}
cids = {(r[0], r[1]) for r in crows}
print(f"[check] samples with phenotype={len(ids)}, with covariates={len(cids)}, both={len(ids & cids)}")
PY
fi

# ---- step-1 variant set: strict QC, autosomal biallelic SNPs, LD-pruned --------------------------
step1_variants_chr() {
  local chr=$1; local pf="${PFILE//\{chrom\}/$chr}" o="$OUT/step1_variants/chr$chr"
  "$PLINK2" --pfile "$pf" "${keep_args[@]}" \
    --maf "$(cfg STEP1_VARIANTS.maf)" --mac "$(cfg STEP1_VARIANTS.mac)" --geno "$(cfg STEP1_VARIANTS.geno)" \
    --hwe "$(cfg STEP1_VARIANTS.hwe)" --snps-only just-acgt --not-chr 23-27 --max-alleles 2 \
    --indep-pairwise $(cfg STEP1_VARIANTS.indep_pairwise | paste -sd' ') \
    --threads 1 --out "$o"
  "$PLINK2" --pfile "$pf" "${keep_args[@]}" --extract "$o.prune.in" --make-pgen --threads 1 --out "$o.pruned"
}
if has_step step1_variants; then
  export -f step1_variants_chr cfg; export PFILE OUT CONFIG YAML_GET PLINK2 KEEP
  printf '%s\n' "${CHROMS[@]}" | xargs -P "$PAR" -I{} bash -c \
    'keep_args=(); [[ $KEEP != none ]] && keep_args=(--keep "$KEEP"); step1_variants_chr {} > "$OUT/logs/step1_variants.chr{}.log" 2>&1'
  : > "$OUT/step1_variants/merge_list.txt"
  for chr in "${CHROMS[@]:1}"; do echo "$OUT/step1_variants/chr$chr.pruned" >> "$OUT/step1_variants/merge_list.txt"; done
  "$PLINK2" --pfile "$OUT/step1_variants/chr${CHROMS[0]}.pruned" --pmerge-list "$OUT/step1_variants/merge_list.txt" pfile \
    --make-pgen --threads "$THREADS" --out "$OUT/step1_variants/${PREFIX}_step1_model_snps" > "$OUT/logs/step1_merge.log" 2>&1
  n=$(grep -vc '^#' "$OUT/step1_variants/${PREFIX}_step1_model_snps.pvar")
  max=$(cfg STEP1_VARIANTS.max_variants)
  echo "[step1_variants] $n LD-pruned variants for step 1 (limit $max)"
  if (( n > max )); then
    echo "Too many step-1 variants: lower the pruning r2 (STEP1_VARIANTS.indep_pairwise) and rerun." >&2; exit 1
  fi
fi

# ---- step 1: whole-genome ridge regression, LOCO predictions -------------------------------------
if has_step step1; then
  lowmem=(); [[ $(cfg STEP1.lowmem --default true) == true ]] && lowmem=(--lowmem --lowmem-prefix "$OUT/step1/tmp_${PREFIX}")
  "$REGENIE" --step 1 --pgen "$OUT/step1_variants/${PREFIX}_step1_model_snps" "${keep_args[@]}" \
    --phenoFile "$PHENO" --phenoColList "$PHENO_COLS" \
    --covarFile "$COVAR" --covarColList "$COVAR_COLS" "${cat_args[@]}" \
    --bt --bsize "$(cfg STEP1.bsize)" "${lowmem[@]}" --threads "$THREADS" \
    --out "$OUT/step1/${PREFIX}_step1"
fi

# ---- step-2 variant set: per-chromosome test variants ----------------------------------------------
step2_variants_chr() {
  local chr=$1; local pf="${PFILE//\{chrom\}/$chr}"
  "$PLINK2" --pfile "$pf" "${keep_args[@]}" --geno "$(cfg STEP2_VARIANTS.geno)" --maf "$(cfg STEP2_VARIANTS.maf)" \
    --max-alleles 2 --make-pgen --threads 1 --out "$OUT/step2_variants/chr$chr"
}
# ---- step 2: association tests with Firth correction ------------------------------------------------
step2_chr() {
  local chr=$1; local firth=()
  [[ $(cfg STEP2.firth --default true) == true ]] && firth=(--firth --pThresh "$(cfg STEP2.pThresh)")
  [[ $(cfg STEP2.firth --default true) == true && $(cfg STEP2.approx --default true) == true ]] && firth+=(--approx)
  [[ $(cfg STEP2.af_cc --default false) == true ]] && firth+=(--af-cc)
  "$REGENIE" --step 2 --pgen "$OUT/step2_variants/chr$chr" "${keep_args[@]}" \
    --phenoFile "$PHENO" --phenoColList "$PHENO_COLS" \
    --covarFile "$COVAR" --covarColList "$COVAR_COLS" "${cat_args[@]}" \
    --bt "${firth[@]}" --bsize "$(cfg STEP2.bsize)" --minMAC "$(cfg STEP2_VARIANTS.min_mac --default 5)" \
    --pred "$OUT/step1/${PREFIX}_step1_pred.list" --threads 1 --gz \
    --out "$OUT/step2/${PREFIX}_chr$chr"
}
for s in step2_variants step2; do
  has_step "$s" || continue
  fn="step2_variants_chr"; [[ $s == step2 ]] && fn="step2_chr"
  export -f "$fn" cfg; export PFILE OUT CONFIG YAML_GET PLINK2 REGENIE KEEP PHENO PHENO_COLS COVAR COVAR_COLS CAT_COLS PREFIX
  printf '%s\n' "${CHROMS[@]}" | xargs -P "$PAR" -I{} bash -c \
    'keep_args=(); [[ $KEEP != none ]] && keep_args=(--keep "$KEEP"); cat_args=(); [[ -n $CAT_COLS ]] && cat_args=(--catCovarList "$CAT_COLS"); '"$fn"' {} > "$OUT/logs/'"$s"'.chr{}.log" 2>&1'
done

# ---- summary: merge chromosomes, genomic inflation, genome-wide significant hits ----------------------
if has_step summary; then
  for trait in ${PHENO_COLS//,/ }; do
    python3 "$HERE/summarize_regenie.py" --out "$OUT/${PREFIX}_${trait}" \
      $(for chr in "${CHROMS[@]}"; do echo "$OUT/step2/${PREFIX}_chr${chr}_${trait}.regenie.gz"; done)
  done
fi
echo "[$(date '+%F %T')] finished: ${STEPS[*]} (logs in $OUT/logs)"
