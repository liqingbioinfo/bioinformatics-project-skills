#!/usr/bin/env bash
# Tiny synthetic GTF + variant list for proximity_genes.R. Simulated coordinates, not real genes.
# Usage: bash tests/make_synthetic_inputs.sh <output_dir>; then
#        Rscript proximity_genes.R --config <output_dir>/test_config.yaml
# Expected: v_inside -> LONG (inside, spans the whole window), NEAR_PLUS, NEAR_MINUS;
#           v_far -> no gene; LNC is dropped by the protein_coding filter.
set -euo pipefail
out="${1:?output dir}"; mkdir -p "$out"; out="$(cd "$out" && pwd)"
{
  printf '##description: synthetic\n'
  printf 'chr1\tTEST\tgene\t100000\t5000000\t.\t+\t.\tgene_id "G1.1"; gene_type "protein_coding"; gene_name "LONG";\n'
  printf 'chr1\tTEST\tgene\t1400000\t1450000\t.\t+\t.\tgene_id "G2.1"; gene_type "protein_coding"; gene_name "NEAR_PLUS";\n'
  printf 'chr1\tTEST\tgene\t600000\t700000\t.\t-\t.\tgene_id "G3.1"; gene_type "protein_coding"; gene_name "NEAR_MINUS";\n'
  printf 'chr1\tTEST\tgene\t1010000\t1020000\t.\t+\t.\tgene_id "G4.1"; gene_type "lncRNA"; gene_name "LNC";\n'
  printf 'chr1\tTEST\ttranscript\t1400000\t1450000\t.\t+\t.\tgene_id "G2.1"; gene_type "protein_coding"; gene_name "NEAR_PLUS";\n'
} > "$out/genes.gtf"
printf 'SNP\tCHR\tPOS\nv_inside\t1\t1000000\nv_far\t2\t1000000\n' > "$out/variants.txt"
cat > "$out/test_config.yaml" <<YAML
BUILD: synthetic
INPUT:
  variants_file: $out/variants.txt
  columns: {id: SNP, chrom: CHR, pos: POS}
REFERENCE:
  gtf: $out/genes.gtf
WINDOW:
  flank_bp: 500000
FILTERS:
  gene_types: [protein_coding]
OUTPUT:
  file: $out/results/proximity_genes.tsv
YAML
echo "Synthetic inputs in $out"
