#!/bin/bash
# Launch record for the four RNA-seq batches (run from this folder, on a login node).
# APA_dapars2_pipeline.sh submits every step itself (coverage, depth, DaPars2 per chromosome, merge),
# so nothing here needs its own SLURM allocation. Paths are /path/to/ placeholders.
#
# Revised 2026-12: the per-chromosome DaPars2 call that used to be run from this file
# (python Dapars2_Multi_Sample.py DaPars2_configure_file.txt <chr>) is now submitted by the pipeline.
set -euo pipefail

export DAPARS2_DIR=/path/to/biosoft/DaPars2/src          # or ./DaPars2/src
GTF=/path/to/RNA-seq/ref/Homo_sapiens.GRCh38.114.gtf.gz   # same GTF as the nf-core/rnaseq run
OUT=/path/to/RNA-seq/AfricanAmerican/processed/APA

for batch in novogene_113.samplesheet_b1 novogene_113.samplesheet_b2 UVA_117.samplesheet_b1 UVA_117.samplesheet_b2; do
    bash ./APA_dapars2_pipeline.sh --input "./${batch}_apa.csv" --gtf "$GTF" --outdir "$OUT/$batch" --threads 8
done
