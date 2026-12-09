#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Step 02: regional (cis + trans) QTL summary statistics for the BF-significant features,
# restricted to genotypes inside the GWAS lead-variant regions. Produces the dense QTL
# source that coloc (step 03) and SMR/HEIDI (step 04) read.
#
# Usage:
#   bash 02_run_tensorqtl_regions.sh --config config/my_project.yaml --analysis Expr
#
# Reads <Analysis>_QTLs (or QTL_ANALYSES.<Analysis>) keys:
#   genotype_22chrs              PLINK2 pfile prefix of all autosomes (QTL cohort genotypes)
#   gwas_leadvar_regions         BED of lead-variant regions (chr, start, end), e.g. lead +/- 500 kb
#   tensorqtl_gwasloci_regions   output prefix for the region-restricted pfile (created if missing)
#   tensorqtl_pheno_subset       phenotype subset written by step 01c (.pheno.txt.gz)
#   qtl_source                   tensorQTL output prefix (a .trans_qtl_pairs.parquet/.txt.gz name is accepted)
#   tensorqtl.maf (0.01), tensorqtl.output_text (false), tensorqtl.covariates (optional)
# and SOFTWARE.plink2 / SOFTWARE.python (python with tensorqtl installed).
#
# Commands are those recorded in the original project config comments:
#   plink2 --pfile <genotype_22chrs> --extract bed1 <regions> --make-pgen --out <subset>
#   python -m tensorqtl <subset> <pheno> <prefix> --mode trans --dosages \
#          --maf_threshold 0.01 --pval_threshold 1 [--output_text]
# --pval_threshold 1 keeps every pair: coloc and HEIDI need dense regional statistics.
# Cis pairs are kept because the phenotype subset from step 01c is a plain table (feature x
# samples, no positions): tensorQTL's trans mode drops pairs within +/-5 Mb only when the
# phenotype file is a BED with positions (checked in tensorqtl 1.0.10 source). Do not pass a
# BED here if cis regions must be covered.
#
# Provenance: Qing (Leah) Li, 2026-12 (config-driven wrapper of the project commands).
# Validation status: bash -n only; tensorQTL and plink2 were not run here.
# -----------------------------------------------------------------------------
set -euo pipefail

CONFIG=""; ANALYSIS="Expr"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) CONFIG=$2; shift 2 ;;
        --analysis) ANALYSIS=$2; shift 2 ;;
        -h|--help) sed -n '2,29p' "$0"; exit 0 ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done
[[ -n "$CONFIG" && -f "$CONFIG" ]] || { echo "Pass --config <config.yaml>" >&2; exit 1; }

# Read one key from the analysis block (generic QTL_ANALYSES.<A> or project <A>_QTLs).
get() {
    python3 - "$CONFIG" "$ANALYSIS" "$1" "${2-__REQUIRED__}" <<'PY'
import sys, yaml
cfg, analysis, key, default = sys.argv[1:]
c = yaml.safe_load(open(cfg))
names = {"expr": "Expr", "apa": "APA", "splice": "Splice"}
a = names.get(analysis.lower())
if a is None: sys.exit("--analysis supports Expr, APA or Splice")
block = (c.get("QTL_ANALYSES") or {}).get(a) or c.get(a + "_QTLs") or {}
node = c if key.startswith("SOFTWARE.") else block
for part in key.split("."):
    node = node.get(part) if isinstance(node, dict) else None
if node is None and key == "qtl_source":
    node = block.get("tensorqtl_gwasloci_trans_parquet")
if node is None:
    if default == "__REQUIRED__": sys.exit(f"Missing config key for {a}: {key}")
    node = default
print(str(node).lower() if isinstance(node, bool) else node)
PY
}

PLINK2=$(get SOFTWARE.plink2 plink2)
PYTHON=$(get SOFTWARE.python python3)
GENO_ALL=$(get genotype_22chrs)
REGIONS=$(get gwas_leadvar_regions)
SUBSET=$(get tensorqtl_gwasloci_regions)
PHENO=$(get tensorqtl_pheno_subset)
OUT=$(get qtl_source)
OUT=${OUT%.trans_qtl_pairs.parquet}; OUT=${OUT%.trans_qtl_pairs.txt.gz}
MAF=$(get tensorqtl.maf 0.01)
TEXT=$(get tensorqtl.output_text false)
COVAR=$(get tensorqtl.covariates "")

for f in "$REGIONS" "$PHENO"; do [[ -s "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }; done
mkdir -p "$(dirname "$SUBSET")" "$(dirname "$OUT")"

if [[ ! -s "$SUBSET.pgen" ]]; then
    echo "[02] Region-restricted genotypes: $SUBSET"
    "$PLINK2" --pfile "$GENO_ALL" --extract bed1 "$REGIONS" --make-pgen --out "$SUBSET"
else
    echo "[02] Using existing region genotypes: $SUBSET"
fi

args=("$SUBSET" "$PHENO" "$OUT" --mode trans --dosages --maf_threshold "$MAF" --pval_threshold 1)
[[ -n "$COVAR" ]] && args+=(--covariates "$COVAR")
[[ "$TEXT" == true ]] && args+=(--output_text)
echo "[02] $PYTHON -m tensorqtl ${args[*]}"
"$PYTHON" -m tensorqtl "${args[@]}"
echo "[02] Done. QTL source prefix: $OUT"
