#!/usr/bin/env bash
# Smoke test of the generic workflow on simulated data (Expr analysis only).
# Runs 01 -> 01b -> 01c -> 03 coloc -> 04 SMR inputs + runner -> 05 combine.
# SMR and PLINK2 are replaced by small stand-ins, so the SMR numbers are placeholders:
# the test checks wiring, file formats and support flags, not SMR statistics.
#
# Usage: bash tests/run_synthetic_test.sh <plink1.9 binary> [work_dir]
# Needs: Rscript with data.table, yaml and coloc; python3 with PyYAML.
set -euo pipefail
PLINK19=${1:?Usage: bash tests/run_synthetic_test.sh <plink1.9 binary> [work_dir]}
WORK=${2:-$(mktemp -d)}
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
C="$WORK/synthetic_project.yaml"

Rscript "$HERE/tests/make_synthetic_project.R" "$WORK" "$PLINK19"

# SMR stand-in: writes BESD placeholders and one .smr row with fixed numbers.
cat > "$WORK/smr_stub.sh" <<'SMR'
#!/usr/bin/env bash
out=""; mk=0; for ((i=1;i<=$#;i++)); do a=${!i}; j=$((i+1)); [[ $a == --out ]] && out=${!j}; [[ $a == --make-besd ]] && mk=1; done
if ((mk)); then touch "$out.besd" "$out.epi" "$out.esi"; exit 0; fi
printf 'probeID\tProbeChr\tGene\tProbe_bp\ttopSNP\ttopSNP_chr\ttopSNP_bp\tA1\tA2\tFreq\tb_GWAS\tse_GWAS\tp_GWAS\tb_eQTL\tse_eQTL\tp_eQTL\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tnsnp_HEIDI\n' > "$out.smr"
printf 'P\t1\tG\t1000000\trs1\t1\t1\tG\tA\t0.35\t0.1\t0.01\t1e-9\t0.5\t0.05\t1e-10\t0.2\t0.03\t1e-8\t0.3\t15\n' >> "$out.smr"
SMR
chmod +x "$WORK/smr_stub.sh"

step() { echo; echo "== $1"; shift; "$@"; }
step "01 lead-variant x feature lm" Rscript "$HERE/01_LeadVariants_Profile_lm_complete.R" --config "$C" --analysis Expr --cohort ALL
step "01b Bonferroni filter"        Rscript "$HERE/01b_LeadVariants_BF_significant.R" --config "$C" --analysis Expr --cohort ALL
step "01c phenotype subset"         Rscript "$HERE/01c_LeadVariants_BF_significant_tensorqtls.R" --config "$C" --analysis Expr
step "03 coloc"                     Rscript "$HERE/coloc.R" --config "$C" --analysis Expr
step "04 SMR/HEIDI (stand-in SMR)"  env SMR_BIN="$WORK/smr_stub.sh" bash "$HERE/GWAS_leadvar_run_SMR_HEIDI.sh" --config "$C" --analysis Expr
step "05 combine"                   Rscript "$HERE/01d_LeadVariants_BF_significant_coloc_smrheidi.R" --config "$C" --analysis Expr

Rscript - "$WORK/results/Expr_EUR_cis_trans_BFsig.coloc_smrheidi.csv" <<'R'
suppressMessages(library(data.table))
d <- fread(commandArgs(TRUE)[1])
stopifnot(nrow(d) == 2L, setequal(d$gene_id, c("GENE_A", "GENE_B")),
          all(d[["coloc_PP.H4.abf"]] > 0.99), all(d$coloc_support),
          all(d$support_coloc0p8_or_SMR))
cat("\nPASS: GENE_A (cis) and GENE_B (trans) are Bonferroni-significant and colocalize (PP.H4 > 0.99)\n")
R
echo "Work directory: $WORK"
