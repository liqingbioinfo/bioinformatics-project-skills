#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Imputed-genotype QC: filter -> merge cohorts -> sample subset/dedup -> PLINK2 QC -> traw export
# -> LD pruning + PCA -> missingness report. One chromosome per job; chromosomes run in parallel.
#
# Usage:
#   bash run_genotype_qc.sh config/genotype_qc.example.yaml            # all steps
#   bash run_genotype_qc.sh config/genotype_qc.example.yaml qc pca     # selected steps
# Steps (in order): filter merge subset qc export pca missing
#
# Provenance: written by Qing (Leah) Li. A configuration-driven wrapper around the commands in
# GenotypeProcessCode_202605.sh (Part 1 and Part 2b), which is kept unchanged as the record of the
# original multi-cohort run. Commands, flags and thresholds are the same; cohort names, paths,
# sample lists and thresholds come from the YAML config.
# Assumption (documented in README): the dosage traw uses the variant list of the QC-passed pgen;
# the original pointed --extract at a hand-made "*.GT.traw.variants" file.
# Validation status: checked with bash -n and run with stub bcftools/plink2 binaries to test the
# control flow only. It has not been run on real genotypes in this form.
# -----------------------------------------------------------------------------
set -euo pipefail

CONFIG="${1:?Usage: bash run_genotype_qc.sh <config.yaml> [step ...]}"; shift
STEPS=("$@"); [[ ${#STEPS[@]} -eq 0 ]] && STEPS=(filter merge subset qc export pca missing)
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
YAML_GET="${YAML_GET:-$HERE/../../config/yaml_get.py}"
cfg() { python3 "$YAML_GET" "$CONFIG" "$@"; }

BCFTOOLS="$(cfg SOFTWARE.bcftools)"
PLINK2="$(cfg SOFTWARE.plink2)"
JOBS="$(cfg SOFTWARE.parallel_jobs --default 1)"
mapfile -t CHROMS < <(cfg CHROMS)
mapfile -t COHORTS < <(python3 -c 'import sys,yaml; [print(c["name"]) for c in yaml.safe_load(open(sys.argv[1]))["COHORTS"]]' "$CONFIG")
OUT="$(cfg OUTPUT.dir)"; PREFIX="$(cfg OUTPUT.prefix)"
MIN_R2="$(cfg IMPUTED_VCF_FILTER.min_r2)"; MIN_MAF_VCF="$(cfg IMPUTED_VCF_FILTER.min_maf)"
MAF="$(cfg GENOTYPE_QC.maf)"; GENO="$(cfg GENOTYPE_QC.geno)"; HWE="$(cfg GENOTYPE_QC.hwe)"
mapfile -t PRUNE < <(cfg PCA.indep_pairwise); PR_WIN="${PRUNE[0]}"; PR_STEP="${PRUNE[1]}"; PR_R2="${PRUNE[2]}"
TARGET_SAMPLES="$(cfg MERGE.target_samples_file --default none)"
mkdir -p "$OUT"/{01_filtered,02_merged,03_subset,04_qc,05_traw,06_pca,07_missing,logs}

cohort_cfg() {  # cohort_cfg <cohort name> <key> [default]
  python3 - "$CONFIG" "$1" "$2" "${3-__NONE__}" <<'PY'
import sys, yaml
cfg, name, key, default = sys.argv[1:]
c = next(c for c in yaml.safe_load(open(cfg))["COHORTS"] if c["name"] == name)
v = c.get(key)
if v is None:
    if default == "__NONE__": sys.exit(f"COHORTS[{name}].{key} missing")
    v = default
print(str(v).lower() if isinstance(v, bool) else v)
PY
}
run_per_chrom() {  # run_per_chrom <function>: runs the function for every chromosome, JOBS at a time
  export -f "$1" cfg cohort_cfg; export CONFIG YAML_GET BCFTOOLS PLINK2 OUT PREFIX MIN_R2 MIN_MAF_VCF \
    MAF GENO HWE PR_WIN PR_STEP PR_R2 TARGET_SAMPLES
  printf '%s\n' "${CHROMS[@]}" | xargs -P "$JOBS" -I{} bash -c "$1 {} > \"$OUT/logs/$1.chr{}.log\" 2>&1"
}
has_step() { local s; for s in "${STEPS[@]}"; do [[ $s == "$1" ]] && return 0; done; return 1; }

# Part 1.1-1.2: imputation-quality filter per cohort and chromosome (SNPs, biallelic, R2 and MAF from INFO).
step_filter() {
  local chr=$1 name vcf set_id by_region samples in region_args sample_args
  for name in $(python3 -c 'import sys,yaml; [print(c["name"]) for c in yaml.safe_load(open(sys.argv[1]))["COHORTS"]]' "$CONFIG"); do
    vcf="$(cohort_cfg "$name" vcf_template)"; vcf="${vcf//\{chrom\}/$chr}"
    set_id="$(cohort_cfg "$name" set_id_chr_pos_ref_alt false)"
    by_region="$(cohort_cfg "$name" split_by_region false)"
    samples="$(cohort_cfg "$name" samples_file none)"
    region_args=(); [[ $by_region == true ]] && region_args=(--regions "chr$chr")
    sample_args=(); [[ $samples != none ]] && sample_args=(-S "$samples")
    in="$vcf"
    [[ -f "$in.csi" || -f "$in.tbi" ]] || "$BCFTOOLS" index "$in"
    if [[ $set_id == true ]]; then   # cohorts with missing IDs get CHROM:POS:REF:ALT
      "$BCFTOOLS" annotate --set-id '%CHROM:%POS:%REF:%ALT' "${region_args[@]}" \
        -Oz -o "$OUT/01_filtered/$name.chr$chr.id.vcf.gz" "$in"
      in="$OUT/01_filtered/$name.chr$chr.id.vcf.gz"; "$BCFTOOLS" index -f "$in"
      region_args=()                 # already restricted to this chromosome
    fi
    "$BCFTOOLS" view -i "R2>$MIN_R2 & MAF>$MIN_MAF_VCF" --types snps -m 2 -M 2 \
      "${region_args[@]}" "${sample_args[@]}" \
      -Oz -o "$OUT/01_filtered/$name.chr$chr.filtered.vcf.gz" "$in"
    "$BCFTOOLS" index -f "$OUT/01_filtered/$name.chr$chr.filtered.vcf.gz"
  done
}

# Part 1.3: merge cohorts per chromosome (a single cohort is copied through).
step_merge() {
  local chr=$1; local files=()
  mapfile -t files < <(ls "$OUT"/01_filtered/*.chr"$chr".filtered.vcf.gz)
  if (( ${#files[@]} > 1 )); then
    "$BCFTOOLS" merge -Oz -o "$OUT/02_merged/$PREFIX.chr$chr.vcf.gz" "${files[@]}"
  else
    cp "${files[0]}" "$OUT/02_merged/$PREFIX.chr$chr.vcf.gz"
  fi
  "$BCFTOOLS" index -f "$OUT/02_merged/$PREFIX.chr$chr.vcf.gz"
}

# Part 1.4-1.5: keep target samples, biallelic sites; remove duplicate SNP records.
step_subset() {
  local chr=$1; local in="$OUT/02_merged/$PREFIX.chr$chr.vcf.gz" tmp="$OUT/03_subset/$PREFIX.chr$chr.tmp.vcf.gz"
  local sample_args=(); [[ $TARGET_SAMPLES != none ]] && sample_args=(-S "$TARGET_SAMPLES")
  "$BCFTOOLS" view "${sample_args[@]}" --max-alleles 2 -Oz -o "$tmp" "$in"
  "$BCFTOOLS" norm --rm-dup snps -Oz -o "$OUT/03_subset/$PREFIX.chr$chr.nodup.vcf.gz" "$tmp"
  "$BCFTOOLS" index -f "$OUT/03_subset/$PREFIX.chr$chr.nodup.vcf.gz"
}

# Part 2b.1-2b.2: VCF -> pgen (hard calls), then MAF / call-rate / HWE filters, ACGT SNPs only.
step_qc() {
  local chr=$1; local vcf="$OUT/03_subset/$PREFIX.chr$chr.nodup.vcf.gz"
  "$PLINK2" --vcf "$vcf" --make-pgen --max-alleles 2 --output-chr chrM --out "$OUT/04_qc/$PREFIX.chr$chr"
  "$PLINK2" --pfile "$OUT/04_qc/$PREFIX.chr$chr" --snps-only just-acgt --maf "$MAF" --geno "$GENO" --hwe "$HWE" \
    --make-pgen --out "$OUT/04_qc/$PREFIX.chr$chr.qc"
}

# Part 2b.3: GT and dosage traw with ALT forced as the counted (effect) allele, as in the original.
step_export() {
  local chr=$1; local vcf="$OUT/03_subset/$PREFIX.chr$chr.nodup.vcf.gz" ea="$OUT/05_traw/$PREFIX.chr$chr.effect_allele"
  grep -v '^#' "$OUT/04_qc/$PREFIX.chr$chr.qc.pvar" | awk -v OFS=' ' '{print $3, $5}' > "$ea"
  "$PLINK2" --vcf "$vcf" --extract "$ea" --ref-allele force "$ea" 2 1 \
    --snps-only just-acgt --maf "$MAF" --hwe "$HWE" --geno "$GENO" \
    --export A-transpose --out "$OUT/05_traw/$PREFIX.chr$chr.GT"
  "$PLINK2" --vcf "$vcf" dosage=DS --extract "$ea" --ref-allele force "$ea" 2 1 \
    --snps-only just-acgt --export A-transpose --out "$OUT/05_traw/$PREFIX.chr$chr.dosage"
}

# Part 2b.4: LD pruning per chromosome (sorted pgen of pruned variants), then merged PCA below.
step_pca() {
  local chr=$1
  "$PLINK2" --pfile "$OUT/04_qc/$PREFIX.chr$chr.qc" --indep-pairwise "$PR_WIN" "$PR_STEP" "$PR_R2" \
    --out "$OUT/06_pca/$PREFIX.chr$chr.prune"
  "$PLINK2" --pfile "$OUT/04_qc/$PREFIX.chr$chr.qc" --extract "$OUT/06_pca/$PREFIX.chr$chr.prune.prune.in" \
    --output-chr chrM --sort-vars --make-pgen --out "$OUT/06_pca/$PREFIX.chr$chr.pruned"
}

# Missingness per sample and variant, before the call-rate filter.
step_missing() {
  local chr=$1
  "$PLINK2" --vcf "$OUT/03_subset/$PREFIX.chr$chr.nodup.vcf.gz" --missing --out "$OUT/07_missing/$PREFIX.chr$chr"
}

for s in filter merge subset qc export pca missing; do
  has_step "$s" || continue
  echo "[$(date '+%F %T')] step $s"
  run_per_chrom "step_$s"
  if [[ $s == pca ]]; then
    : > "$OUT/06_pca/merge_list.txt"
    for chr in "${CHROMS[@]:1}"; do echo "$OUT/06_pca/$PREFIX.chr$chr.pruned" >> "$OUT/06_pca/merge_list.txt"; done
    "$PLINK2" --pfile "$OUT/06_pca/$PREFIX.chr${CHROMS[0]}.pruned" --pmerge-list "$OUT/06_pca/merge_list.txt" pfile \
      --make-pgen --out "$OUT/06_pca/$PREFIX.all.pruned"
    "$PLINK2" --pfile "$OUT/06_pca/$PREFIX.all.pruned" --pca "$(cfg PCA.n_pcs --default 10)" \
      --out "$OUT/06_pca/$PREFIX.all.pruned.pca"
  fi
done
echo "[$(date '+%F %T')] finished: ${STEPS[*]}  (per-chromosome logs in $OUT/logs)"
