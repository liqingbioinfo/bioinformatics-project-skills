# Alternative polyadenylation (APA) from RNA-seq BAMs · DaPars2

**Status: under development.** The SLURM wrapper `APA_dapars2_pipeline.sh` works on nf-core/rnaseq output. It is being turned into a Nextflow pipeline (working name **rnaapa**, intended for nf-core; not yet started or proposed). The wrapper was revised in 2026-12 (fixes listed below) and has not been run since.

**Purpose.** Estimate 3′UTR alternative-polyadenylation usage per sample from standard RNA-seq. For each 3′UTR, DaPars2 finds a de novo proximal poly(A) site from the coverage drop and reports **PDUI** (percentage of distal poly(A) site usage, 0–1) per sample. The PDUI matrix is the APA phenotype for differential APA and for 3′aQTL mapping (M2 · QTLs).

```
nf-core/rnaseq (star_salmon) ─► star_salmon/<sample>.markdup.sorted.bam
                                        │
GTF ─► BED12 ─► 3'UTR annotation        ├─► coverage bedGraph (.wig)      1 job / sample
                                        └─► mapped-read depth             1 job / sample
                                                      │
                     DaPars2 per chromosome (joint, all samples)   1 job / chromosome
                                                      │
                     merged/dapars2.all_chr.txt  (3'UTR events × sample PDUI)
```

## Run

```bash
export DAPARS2_DIR=/path/to/DaPars2/src
bash APA_dapars2_pipeline.sh --input samplesheet_apa.csv --gtf /path/to/Homo_sapiens.GRCh38.114.gtf.gz \
     --outdir /abs/path/to/APA/batch1 --threads 8
```

Run it on a login node: it only prepares the annotation and submits SLURM jobs. Each job depends on the ones before it (`afterok`). [`sbatch.sh`](sbatch.sh) records the commands for the four batches.

**Options**

| Option | Default | Meaning |
| --- | --- | --- |
| `--dapars_dir` | `$DAPARS2_DIR` | DaPars2 `src/` folder |
| `--python` | `python3` | Python with numpy and scipy, for DaPars2 |
| `--threads` | 8 | CPUs per chromosome job (`Num_Threads`) |
| `--coverage_threshold` | 10 | DaPars2 `Coverage_threshold` |
| `--chroms` | all contigs in the 3′UTR annotation | File with one contig per line, in annotation naming (e.g. `chr1`), to restrict the run |
| `--addchr` | `auto` | Add `chr` where missing, to annotation and coverage alike. `no` leaves names as they are |
| `--depth_flag` | 260 | `samtools view -c -F` flag for the depth count (260 = skip unmapped and secondary) |
| `--resume` | — | Start at `wig`, `depth`, `dapars` or `merge`, reusing earlier outputs |

Each step also skips any output that already exists and isn't empty, so rerunning the same command resubmits only failed or missing work.

## Inputs

**Samplesheet:** CSV with a header line and two columns, sample name and BAM path. Relative paths are resolved against the samplesheet's folder.
```
Sample,BAM_PATH
S001,/path/to/results/rnaseq/star_salmon/S001.markdup.sorted.bam
```

**BAMs:**
- The coordinate-sorted genome BAMs from nf-core/rnaseq with `--aligner star_salmon`, plus their `.bai`.
- Duplicates are marked, not removed, so they count in both the coverage and the depth.

**Tools:** bedtools (including the legacy `subtractBed` name, used by `DaPars_Extract_Anno.py`), samtools, UCSC `gtfToGenePred` and `genePredToBed`, gawk, SLURM, and Python 3 with numpy and scipy.

**GTF:** the same GTF as the rnaseq run. Ensembl (no `chr`) and GENCODE/UCSC (`chr`) both work with `--addchr auto`.

## Outputs (`--outdir`)

| Path | Content |
| --- | --- |
| `annotation/3UTR_annotation.bed` | 3′UTR regions from `DaPars_Extract_Anno.py` |
| `wig/<sample>.wig` | Coverage bedGraph (`bedtools genomecov -bg -split`) |
| `depth/<sample>.depth`, `mapping_wig_location_with_depth.txt` | Mapped-read counts, in samplesheet order |
| `sample_order.txt` | Sample order of the WIG list, depth file and PDUI columns |
| `DaPars2_configure_file.txt` | DaPars2 config |
| `dapars_output/dapars2_<chr>/dapars2_result_temp.<chr>.txt` | Per-chromosome results |
| `merged/dapars2.all_chr.txt` | All chromosomes, one header: `Gene`, `fit_value`, `Predicted_Proximal_APA`, `Loci`, then one `<wig path>_PDUI` column per sample, in `sample_order.txt` order |
| `slurm_logs/` | One log per job |

## Fixes in the 2026-12 revision

1. **Depths could be assigned to the wrong samples.** DaPars2 matches the depth file to the WIG list by line position. The old wrapper wrote depths in samplesheet order but listed WIG files with a glob, which is alphabetical. The four batch samplesheets are not in alphabetical order, so normalization factors were likely swapped between samples. A missing BAM or a leftover `.wig` shifted them further.
   - **Results from the first version should be regenerated.**
   - Both lists now come from one ordered sample list, written to `sample_order.txt`.
   - The run stops if any BAM or depth is missing.
2. **Output went to the wrong place.** `Output_directory=/dapars_output/dapars2` became `dapars_output/dapars2_<chr>` relative to the job's working directory, because DaPars2 strips the leading `/` (line 112). Jobs now run from `--outdir` with a relative path.
3. **`chr` prefix:** it was added to every BED12 line, so GENCODE GTFs got `chrchr1`. It is now added only where missing, to annotation and coverage alike.
4. **DaPars2 and the merge are submitted by the wrapper** instead of by hand. Per-chromosome jobs get `--threads` CPUs; they had 1 CPU for 8 threads.
5. **Partial files:** coverage, depth and merged files are written to `.tmp` and renamed on success, so a failed job doesn't leave a partial file that a rerun would skip.
6. **No hard-coded paths.** Tools are checked up front. Windows line endings and duplicate sample names in the samplesheet are caught.

## Design notes and limits

- **Run all samples of a study together.** DaPars2 estimates the proximal site jointly across the samples of a run. Running batches separately, as `sbatch.sh` does now, gives each batch its own proximal sites, so PDUIs aren't directly comparable across batches. For 3′aQTL mapping, prefer one joint run and correct batch as a covariate.
- **Coverage-based inference.** DaPars2 infers APA from the 3′UTR coverage drop, not from poly(A) reads. 3′ bias (degraded RNA, low RIN), intronic polyadenylation and overlapping genes all affect PDUI. Check the RNA-seq QC (rnaseq MultiQC, gene-body coverage) first.
- **Strand:** coverage is not strand-specific. Overlapping antisense 3′UTRs can mix.
- **Filtering for QTLs:** follow the 3′aQTL convention:
  - drop events with PDUI missing in many samples
  - impute the rest
  - inverse-normal transform
  The DaPars2 authors' [3aQTL-pipe](https://github.com/3UTR/3aQTL-pipe) documents one such workflow.

## Toward a Nextflow pipeline (rnaapa)

Each wrapper step maps onto one Nextflow process:

| Step | Process | Tool | Parallel over |
| --- | --- | --- | --- |
| GTF → BED12 → 3′UTR annotation | `PREPARE_3UTR` | UCSC `gtfToGenePred`, `genePredToBed`; `DaPars_Extract_Anno.py` | once |
| Coverage | `BEDTOOLS_GENOMECOV` | bedtools | sample |
| Depth | `SAMTOOLS_VIEW_COUNT` | samtools | sample |
| DaPars2 | `DAPARS2_CHR` | DaPars2 | chromosome |
| Merge, filter, impute | `MERGE_PDUI` | Python/R | once |

**Plan:**
- **Input:** a samplesheet of `sample,bam,bai`, or nf-core/rnaseq's `samplesheets/samplesheet_with_bams.csv` (written with `--save_align_intermeds`).
- **Reuse:** check nf-core/modules for existing bedtools, samtools and UCSC modules.
- **New modules:** DaPars2 needs a local module and its own container (Python with numpy and scipy, plus the DaPars2 scripts at a pinned commit).
- **Before proposing it to nf-core:** follow the nf-core new-pipeline process (proposal on the nf-core Slack, template from `nf-core pipelines create`), and check that no existing or proposed pipeline already covers APA.

## DaPars2 (third-party)

`DaPars2/` is a clone of [3UTR/DaPars2](https://github.com/3UTR/DaPars2) (v2.1, GPL-3.0), including its own `.git` folder and a 25 MB test dataset. Choose one:
- **Git submodule** pinned to a commit (`git submodule add https://github.com/3UTR/DaPars2 APA/DaPars2`).
- **Remove it** and document the install (`git clone`, then `--dapars_dir`).

As it stands, `git add` records the nested repository as an embedded gitlink, not as files, so clones of your repository get an empty `DaPars2/` folder.

**Citation:** Li L. et al., *Nature Genetics* 2021 (doi:10.1038/s41588-021-00864-5); Feng X. et al., *NAR* 2018.
