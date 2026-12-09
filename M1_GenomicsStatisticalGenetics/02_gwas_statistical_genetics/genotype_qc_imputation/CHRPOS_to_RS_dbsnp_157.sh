#!/bin/bash
#SBATCH --job-name=annotate_rs
#SBATCH --array=1-22
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/annotate_rs_%a.out
#SBATCH --error=logs/annotate_rs_%a.err
# -----------------------------------------------------------------------------
# Add dbSNP rsIDs to imputed per-chromosome VCFs (GRCh37 here: GCF_000001405.25 = GRCh37.p13).
#
# Fixed 2026-12 (Qing Li):
#   * `bcftools index` and the verification step used a relative file name, but the output is written
#     to an absolute path, so both failed unless the job ran in the output directory. All paths are now
#     built from IN_DIR / OUT_DIR.
#   * rsIDs are transferred only when CHROM, POS, REF and ALT all match (--pair-logic exact), so a
#     multi-allelic dbSNP record no longer gives its rsID to a different allele at the same position.
#     dbSNP stores multi-allelic sites on one line; DBSNP_SPLIT is the same file split into biallelic
#     records once with `bcftools norm -m -any` (see below).
#   * `set -euo pipefail`, and the verification counts are written to a file.
# The dbSNP contig names ("1", "2", ...) must match the VCF's (check with `bcftools view -h`).
# Requires bcftools >= 1.18 (for --pair-logic).
# -----------------------------------------------------------------------------
set -euo pipefail
module load bcftools

i=${SLURM_ARRAY_TASK_ID}
IN_DIR=/path/to/MethExp/Meth_UVA/SNPsImputation2019/plink/hg19
OUT_DIR=$IN_DIR/annot_with_hg19
DBSNP=/path/to/ref/NCBI/dbsnp_157/GCF_000001405.25.chrnum.gz
DBSNP_SPLIT=/path/to/ref/NCBI/dbsnp_157/GCF_000001405.25.chrnum.split.vcf.gz
# One-off, before the array job:
#   bcftools norm -m -any -Oz -o "$DBSNP_SPLIT" "$DBSNP" && bcftools index -t "$DBSNP_SPLIT"

IN_VCF=$IN_DIR/chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
OUT_VCF=$OUT_DIR/chr${i}.dose.filter.recode.R03.bgzip.hg19.rs.vcf.gz
mkdir -p "$OUT_DIR" logs
[[ -s "$DBSNP_SPLIT" ]] || { echo "Missing split dbSNP file: $DBSNP_SPLIT (see the one-off command above)" >&2; exit 1; }
# annotate needs an indexed input VCF
[[ -f "$IN_VCF.tbi" || -f "$IN_VCF.csi" ]] || bcftools index -t "$IN_VCF"

bcftools annotate \
  -a "$DBSNP_SPLIT" \
  -c ID \
  --pair-logic exact \
  --threads 4 \
  -O z \
  -o "$OUT_VCF" \
  "$IN_VCF"

bcftools index -t -f "$OUT_VCF"

# Verify: how many records got an rsID, kept no ID ("."), or kept another ID (e.g. chr:pos:ref:alt).
bcftools query -f '%ID\n' "$OUT_VCF" |
  awk -v chr="chr${i}" 'BEGIN { rs = 0; dot = 0; other = 0 }
       /^rs[0-9]+$/ { rs++; next }
       $0 == "."    { dot++; next }
                    { other++ }
       END { printf "%s\trsID=%d\tno_match=%d\tother=%d\n", chr, rs, dot, other }' |
  tee "$OUT_DIR/chr${i}.rsid_annotation_counts.tsv"
