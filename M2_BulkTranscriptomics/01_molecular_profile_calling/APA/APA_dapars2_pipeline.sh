#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Alternative polyadenylation (APA) from nf-core/rnaseq genome BAMs with DaPars2, on SLURM.
#
#   GTF -> BED12 -> 3'UTR annotation (DaPars_Extract_Anno.py)
#   BAM -> per-sample coverage bedGraph ("wig") with bedtools genomecov -bg -split   [1 job / sample]
#   BAM -> sequencing depth (samtools view -c)                                      [1 job / sample]
#   DaPars2 (Dapars2_Multi_Sample.py) per chromosome                                [1 job / chromosome]
#   merge per-chromosome results -> merged/<prefix>.all_chr.txt                    [1 job]
# Jobs are chained with --dependency=afterok, so one call submits the whole workflow.
#
# Usage:
#   bash APA_dapars2_pipeline.sh --input samplesheet.csv --gtf annotation.gtf.gz --outdir /abs/outdir \
#        [--dapars_dir /path/to/DaPars2/src] [--python python3] [--threads 8] [--coverage_threshold 10] \
#        [--chroms chroms.txt] [--addchr auto|yes|no] [--depth_flag 260] [--resume wig|depth|dapars|merge]
#
# Samplesheet: CSV with a header line; columns sample,bam (any header names). BAMs are the coordinate-sorted
#   genome BAMs from nf-core/rnaseq: <outdir>/star_salmon/<sample>.markdup.sorted.bam (+ .bai).
#   Relative BAM paths are resolved against the samplesheet's folder.
#
# Revised 2026-12 (Qing Li). Changes from the first version:
#   * BUG FIX: DaPars2 pairs sequencing depths with WIG files by position (load_sequencing_depth reads
#     the depth file in line order). The old wrapper wrote depths in samplesheet order but listed
#     WIG files with a glob (alphabetical order), so depths could be assigned to the wrong samples,
#     and a missing BAM or a leftover .wig shifted every later sample. Both lists are now written
#     from the same ordered sample list, and the run stops if any sample lacks a BAM or a depth.
#   * BUG FIX: Output_directory was "/dapars_output/dapars2". DaPars2 strips leading "/" from
#     Output_directory (Dapars2_Multi_Sample.py, line 112), so results went to a folder relative to
#     wherever the job ran. DaPars2 now runs from OUTDIR with a relative Output_directory.
#   * BED12 conversion added "chr" to every line, which breaks GENCODE/UCSC GTFs that already have it.
#     "chr" is now added only when missing, to both the annotation and the coverage files
#     (--addchr auto), so they always match. Ensembl MT becomes chrMT on both sides.
#   * DaPars2 per-chromosome jobs and the merge step are submitted here (they were commented out and
#     run by hand through sbatch.sh). Per-chromosome jobs get --threads CPUs (was 1 CPU for 8 threads).
#   * Coverage and depth files are written to a temporary name and renamed when complete, so a failed
#     job never leaves a partial file that a rerun would skip.
#   * No hard-coded paths: DaPars2 location from --dapars_dir or $DAPARS2_DIR; samtools is checked.
#   * Samplesheet: Windows line endings stripped, duplicate sample names rejected, BAMs checked up front.
# Validation status: not yet run in this form. bash -n only.
#
# Read counts for the depth file: samtools view -c -F <depth_flag>. Default 260 (unmapped + secondary
# excluded), as in the first version, so results stay comparable. Duplicates are only marked by
# nf-core/rnaseq, so they are counted, in the coverage and in the depth alike. For paired-end data both
# mates are counted; this is consistent across samples, which is what DaPars2's normalization needs.
# -----------------------------------------------------------------------------
set -euo pipefail

usage() {
    sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
}

# ── modules (ACCRE); harmless to remove elsewhere if the tools are on PATH ────
if command -v module >/dev/null 2>&1; then
    module load StdEnv/2023 StdEnvACCRE/2023 2>/dev/null || true
    module load kent_tools/486 bedtools/2.31.0 samtools 2>/dev/null || true
fi

# ── defaults ──────────────────────────────────────────────────
THREADS=8
COVERAGE_THRESHOLD=10
PREFIX="dapars2"
DAPARS="${DAPARS2_DIR:-}"
PYTHON="python3"
ADDCHR="auto"          # auto | yes | no
DEPTH_FLAG=260
CHROMS_FILE=""
RESUME="none"          # none | wig | depth | dapars | merge
JOB_MEM="10G";  JOB_TIME="1-00:00:00"          # coverage and depth jobs
DAPARS_MEM="20G"; DAPARS_TIME="2-00:00:00"     # per-chromosome DaPars2 jobs

while [[ $# -gt 0 ]]; do
    case $1 in
        --input)              SAMPLE_SHEET="$2"; shift 2 ;;
        --gtf)                GTF_FILE="$2"; shift 2 ;;
        --outdir)             OUTDIR="$2"; shift 2 ;;
        --dapars_dir)         DAPARS="$2"; shift 2 ;;
        --python)             PYTHON="$2"; shift 2 ;;
        --threads)            THREADS="$2"; shift 2 ;;
        --coverage_threshold) COVERAGE_THRESHOLD="$2"; shift 2 ;;
        --chroms)             CHROMS_FILE="$2"; shift 2 ;;
        --addchr)             ADDCHR="$2"; shift 2 ;;
        --depth_flag)         DEPTH_FLAG="$2"; shift 2 ;;
        --resume)             RESUME="$2"; shift 2 ;;
        -h|--help)            usage ;;
        *) echo "Unknown option: $1" >&2; usage ;;
    esac
done
[[ -z "${SAMPLE_SHEET:-}" || -z "${GTF_FILE:-}" || -z "${OUTDIR:-}" ]] && usage
[[ "$OUTDIR" == /* ]] || { echo "ERROR: --outdir must be an absolute path" >&2; exit 1; }
[[ "$RESUME" =~ ^(none|wig|depth|dapars|merge)$ ]] || { echo "ERROR: --resume must be wig, depth, dapars or merge" >&2; exit 1; }
[[ "$ADDCHR" =~ ^(auto|yes|no)$ ]] || { echo "ERROR: --addchr must be auto, yes or no" >&2; exit 1; }
[[ -n "$DAPARS" && -f "$DAPARS/Dapars2_Multi_Sample.py" ]] || {
    echo "ERROR: DaPars2 not found. Pass --dapars_dir /path/to/DaPars2/src or set DAPARS2_DIR." >&2; exit 1; }
for tool in samtools bedtools subtractBed gtfToGenePred genePredToBed gawk sbatch "$PYTHON"; do   # subtractBed: legacy bedtools name used by DaPars_Extract_Anno.py
    command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: '$tool' not found on PATH" >&2; exit 1; }
done
step_at_or_after() {   # true if the run starts at or before step $1 (i.e. step $1 must run)
    local order=(none wig depth dapars merge) want="$1" i_r=0 i_w=0 i
    for i in "${!order[@]}"; do [[ ${order[$i]} == "$RESUME" ]] && i_r=$i; [[ ${order[$i]} == "$want" ]] && i_w=$i; done
    (( i_r <= i_w ))
}

mkdir -p "$OUTDIR"/{annotation,wig,depth,slurm_logs,dapars_output,merged}

# ── samplesheet → ordered SAMPLES / BAMS arrays ──────────────
SHEET_DIR=$(dirname "$(realpath "$SAMPLE_SHEET")")
SAMPLES=(); BAMS=()
while IFS=',' read -r sample bam _rest; do
    sample=${sample//$'\r'/}; bam=${bam//$'\r'/}
    [[ -z "$sample" ]] && continue
    [[ "$bam" == /* ]] || bam="$SHEET_DIR/$bam"
    SAMPLES+=("$sample"); BAMS+=("$bam")
done < <(tail -n +2 "$SAMPLE_SHEET")
(( ${#SAMPLES[@]} > 0 )) || { echo "ERROR: no samples in $SAMPLE_SHEET" >&2; exit 1; }
dups=$(printf '%s\n' "${SAMPLES[@]}" | sort | uniq -d)
[[ -z "$dups" ]] || { echo "ERROR: duplicated sample names: $dups" >&2; exit 1; }
missing=0
for i in "${!BAMS[@]}"; do
    [[ -s "${BAMS[$i]}" ]] || { echo "ERROR: BAM not found for ${SAMPLES[$i]}: ${BAMS[$i]}" >&2; missing=1; }
done
(( missing == 0 )) || exit 1

echo "======================================================"
echo " DaPars2 APA pipeline"
echo " Samplesheet : $SAMPLE_SHEET (${#SAMPLES[@]} samples)"
echo " GTF         : $GTF_FILE"
echo " Output dir  : $OUTDIR"
echo " DaPars2     : $DAPARS"
echo " Resume from : $RESUME"
echo "======================================================"

# submit_job <name> <log> <afterok deps "id:id" or ""> <cpus> <mem> <time> <body> → prints job ID
submit_job() {
    local name="$1" log="$2" deps="$3" cpus="$4" mem="$5" time="$6" body="$7" dep_line=""
    [[ -n "$deps" ]] && dep_line="#SBATCH --dependency=afterok:${deps}"
    sbatch --parsable <<EOF
#!/bin/bash
#SBATCH --job-name=${name}
#SBATCH --cpus-per-task=${cpus}
#SBATCH --mem=${mem}
#SBATCH --time=${time}
#SBATCH --output=${log}
${dep_line}
set -euo pipefail
${body}
EOF
}
join_jids() { local IFS=':'; echo "$*"; }

# chr-prefix filter: adds "chr" to column 1 unless already present (track/comment lines untouched)
ADD_CHR_AWK='BEGIN{OFS="\t"} /^(track|#)/{print; next} { if ($1 !~ /^chr/) $1 = "chr" $1; print }'
add_chr_cmd() { if [[ "$ADDCHR" == "no" ]]; then echo "cat"; else echo "gawk '$ADD_CHR_AWK'"; fi; }
if [[ "$ADDCHR" == "auto" ]]; then
    first_sq=$(samtools view -H "${BAMS[0]}" | gawk '$1=="@SQ"{sub("SN:","",$2); print $2; exit}')
    echo " BAM contigs : first is '$first_sq'; 'chr' added where missing (annotation and coverage alike)"
fi

###############################################################
# STEP 1 — GTF → BED12, transcript→gene map, 3'UTR annotation (local, fast)
###############################################################
GTF_BASE=$(basename "$GTF_FILE"); GTF_BASE=${GTF_BASE%.gz}; GTF_BASE=${GTF_BASE%.gtf}
BED12="$OUTDIR/annotation/${GTF_BASE}.bed12"
IDMAP="$OUTDIR/annotation/IDmapping.txt"
THREEUTR="$OUTDIR/annotation/3UTR_annotation.bed"
if step_at_or_after none; then
    if [[ ! -s "$BED12" ]]; then
        echo "[1a] GTF → BED12"
        gzip -cdf "$GTF_FILE" > "$OUTDIR/annotation/${GTF_BASE}.gtf"      # gtfToGenePred needs a plain file
        gtfToGenePred "$OUTDIR/annotation/${GTF_BASE}.gtf" stdout | genePredToBed /dev/stdin stdout \
            | eval "$(add_chr_cmd)" > "$BED12.tmp" && mv "$BED12.tmp" "$BED12"
    fi
    if [[ ! -s "$IDMAP" ]]; then
        echo "[1b] transcript → gene name map"
        { printf '#name\tname2\n'
          gzip -cdf "$GTF_FILE" | gawk 'BEGIN{OFS="\t"} $3=="transcript" {
              tx=""; g=""
              if (match($0, /transcript_id "([^"]+)"/, a)) tx=a[1]
              if (match($0, /gene_name "([^"]+)"/, b)) g=b[1]
              if (tx != "" && g != "") print tx, g }'; } > "$IDMAP.tmp" && mv "$IDMAP.tmp" "$IDMAP"
    fi
    if [[ ! -s "$THREEUTR" ]]; then
        echo "[1c] DaPars_Extract_Anno.py"
        "$PYTHON" "$DAPARS/DaPars_Extract_Anno.py" -b "$BED12" -s "$IDMAP" -o "$THREEUTR.tmp" && mv "$THREEUTR.tmp" "$THREEUTR"
    fi
fi
[[ -s "$THREEUTR" ]] || { echo "ERROR: missing 3'UTR annotation $THREEUTR" >&2; exit 1; }

###############################################################
# STEP 2 — coverage (bedGraph, called .wig by DaPars2) and depth, one job each per sample
###############################################################
WIGS=(); DEPTHS=(); prep_jids=()
for i in "${!SAMPLES[@]}"; do
    s=${SAMPLES[$i]}; bam=${BAMS[$i]}
    wig="$OUTDIR/wig/${s}.wig"; dep="$OUTDIR/depth/${s}.depth"
    WIGS+=("$wig"); DEPTHS+=("$dep")
    if step_at_or_after wig && [[ ! -s "$wig" ]]; then
        jid=$(submit_job "wig_${s}" "$OUTDIR/slurm_logs/wig_${s}.log" "" 1 "$JOB_MEM" "$JOB_TIME" \
"bedtools genomecov -ibam '$bam' -bg -split | $(add_chr_cmd) > '$wig.tmp'
mv '$wig.tmp' '$wig'")
        prep_jids+=("$jid")
    fi
    if step_at_or_after depth && [[ ! -s "$dep" ]]; then
        jid=$(submit_job "depth_${s}" "$OUTDIR/slurm_logs/depth_${s}.log" "" 2 4G "0-06:00:00" \
"n=\$(samtools view -@ 2 -c -F $DEPTH_FLAG '$bam')
printf '%s\t%s\n' '$wig' \"\$n\" > '$dep.tmp'
mv '$dep.tmp' '$dep'")
        prep_jids+=("$jid")
    fi
done
echo "[2] submitted ${#prep_jids[@]} coverage/depth job(s)"

###############################################################
# STEP 3 — DaPars2 config and per-chromosome jobs (after all coverage/depth jobs)
###############################################################
CONFIG="$OUTDIR/DaPars2_configure_file.txt"
DEPTH_FILE="$OUTDIR/mapping_wig_location_with_depth.txt"
if [[ -n "$CHROMS_FILE" ]]; then
    mapfile -t CHROMS < <(grep -v '^\s*$' "$CHROMS_FILE")
else
    mapfile -t CHROMS < <(cut -f1 "$THREEUTR" | sort -u)
fi
wig_list=$(IFS=','; echo "${WIGS[*]}")
cat > "$CONFIG" <<EOF
# Written by APA_dapars2_pipeline.sh. WIG order = depth-file order = samplesheet order.
Annotated_3UTR=$THREEUTR
Aligned_Wig_files=$wig_list
# Relative on purpose: DaPars2 strips a leading "/" and appends _<chr>; jobs run from OUTDIR.
Output_directory=dapars_output/$PREFIX
Output_result_file=$PREFIX
Coverage_threshold=$COVERAGE_THRESHOLD
Num_Threads=$THREADS
sequencing_depth_file=$DEPTH_FILE
EOF
SAMPLE_ORDER="$OUTDIR/sample_order.txt"
printf '%s\n' "${SAMPLES[@]}" > "$SAMPLE_ORDER"

# Assemble the depth file in samplesheet order inside the first DaPars2 job's dependency chain.
depth_files=$(printf "'%s' " "${DEPTHS[@]}")
prep_dep=$(join_jids "${prep_jids[@]+"${prep_jids[@]}"}")
assemble_jid=$(submit_job "dapars_depth" "$OUTDIR/slurm_logs/assemble_depth.log" "$prep_dep" 1 1G "0-00:30:00" \
"for f in $depth_files; do [[ -s \"\$f\" ]] || { echo \"missing depth: \$f\" >&2; exit 1; }; done
cat $depth_files > '$DEPTH_FILE.tmp'
[[ \$(wc -l < '$DEPTH_FILE.tmp') -eq ${#SAMPLES[@]} ]] || { echo 'depth file has the wrong number of lines' >&2; exit 1; }
mv '$DEPTH_FILE.tmp' '$DEPTH_FILE'")

dapars_jids=()
if step_at_or_after dapars; then
    for chr in "${CHROMS[@]}"; do
        res="$OUTDIR/dapars_output/${PREFIX}_${chr}/${PREFIX}_result_temp.${chr}.txt"
        [[ -s "$res" ]] && continue
        jid=$(submit_job "dapars_${chr}" "$OUTDIR/slurm_logs/dapars_${chr}.log" "$assemble_jid" "$THREADS" "$DAPARS_MEM" "$DAPARS_TIME" \
"cd '$OUTDIR'
'$PYTHON' '$DAPARS/Dapars2_Multi_Sample.py' '$CONFIG' '$chr'")
        dapars_jids+=("$jid")
    done
fi
echo "[3] submitted ${#dapars_jids[@]} DaPars2 chromosome job(s)"

###############################################################
# STEP 4 — merge per-chromosome results (one header)
###############################################################
MERGED="$OUTDIR/merged/${PREFIX}.all_chr.txt"
merge_dep=$(join_jids "$assemble_jid" "${dapars_jids[@]+"${dapars_jids[@]}"}")
merge_jid=$(submit_job "dapars_merge" "$OUTDIR/slurm_logs/merge.log" "$merge_dep" 1 4G "0-02:00:00" \
"cd '$OUTDIR'
shopt -s nullglob
files=(dapars_output/${PREFIX}_*/${PREFIX}_result_temp.*.txt)
(( \${#files[@]} > 0 )) || { echo 'no DaPars2 results found' >&2; exit 1; }
gawk 'FNR==1 && NR!=1 {next} {print}' \"\${files[@]}\" > '$MERGED.tmp'
mv '$MERGED.tmp' '$MERGED'
echo \"merged \${#files[@]} chromosome file(s): \$(( \$(wc -l < '$MERGED') - 1 )) 3'UTR events\"")

echo ""
echo "======================================================"
echo " Submitted. Sample order (WIG = depth = PDUI columns): $SAMPLE_ORDER"
echo " Merge job $merge_jid → $MERGED"
echo " Monitor: squeue -u \$USER ; logs in $OUTDIR/slurm_logs/"
echo "======================================================"
