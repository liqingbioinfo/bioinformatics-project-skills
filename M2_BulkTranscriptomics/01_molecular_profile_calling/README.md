# M2 · 01 Molecular profile calling (bulk RNA-seq)

**Purpose.** Turn bulk RNA-seq reads into three molecular phenotypes, each from one aligned set of reads:
- **gene and transcript expression**
- **splicing**
- **3′UTR alternative polyadenylation (APA)**

These are the inputs to differential analysis and to QTL mapping (expression QTLs, splicing QTLs, 3′aQTLs) later in M2.

```
FASTQ ─► nf-core/rnaseq 3.28.0 (STAR + Salmon) ─┬─► expression: Salmon gene / transcript counts and TPM
                                                ├─► genome BAM  star_salmon/<sample>.markdup.sorted.bam
                                                │      ├─► nf-core/rnasplice 2.0.1 (source: genome_bam)   splicing: rMATS, DEXSeq / edgeR exon usage, LeafCutter
                                                │      └─► APA/ (DaPars2; → rnaapa, in development)        APA: 3'UTR PDUI per sample
                                                └─► transcriptome BAM / Salmon folders
                                                       └─► nf-core/rnasplice 2.0.1 (source: transcriptome_bam or salmon_results)
                                                                                                           transcript usage: DEXSeq DTU, SUPPA2
```

Align once with nf-core/rnaseq; rnasplice and APA start from its BAMs, so all three phenotypes come from the same alignments, reference and sample QC.

| Step | Tool (version) | Input | Output used downstream | Status |
| --- | --- | --- | --- | --- |
| 1 · Alignment and expression | [nf-core/rnaseq](https://nf-co.re/rnaseq/3.28.0) 3.28.0 | FASTQ | Salmon counts and TPM; genome BAMs; transcriptome BAMs | Template [`config/rnaseq.params.yaml`](config/rnaseq.params.yaml) · not run from this file |
| 2 · Splicing | [nf-core/rnasplice](https://nf-co.re/rnasplice/2.0.1) 2.0.1 | rnaseq BAMs or Salmon folders | Differential splicing tables per contrast; LeafCutter intron clusters | Template [`config/rnasplice.params.yaml`](config/rnasplice.params.yaml) · not run from this file |
| 3 · APA | DaPars2 v2.1 via [`APA/`](APA/) | rnaseq genome BAMs | PDUI matrix (3′UTR × sample) | SLURM wrapper, revised 2026-12, not yet rerun · Nextflow version (rnaapa) in development |

Parameter names in both templates were checked against each pipeline's nf-co.re parameter page (2026-12).

## 1 · nf-core/rnaseq 3.28.0

**Samplesheet:** `sample,fastq_1,fastq_2,strandedness`. Use `strandedness = auto` to let Salmon infer it. Rows with the same `sample` are merged as technical replicates.

```csv
sample,fastq_1,fastq_2,strandedness
S001,/path/to/S001_L001_R1.fastq.gz,/path/to/S001_L001_R2.fastq.gz,auto
S001,/path/to/S001_L002_R1.fastq.gz,/path/to/S001_L002_R2.fastq.gz,auto
S002,/path/to/S002_R1.fastq.gz,/path/to/S002_R2.fastq.gz,auto
```

**Run**
```bash
# 1. installation check on the bundled test data
nextflow run nf-core/rnaseq -r 3.28.0 -profile test,singularity --outdir results_test
# 2. real run: pinned version; cluster resources go in -c, not in the params file
nextflow run nf-core/rnaseq -r 3.28.0 -profile singularity \
  -params-file config/rnaseq.params.yaml -c /path/to/institution.config -resume
```

**Key settings in the template**
- `aligner: star_salmon`: produces the genome BAMs that rnasplice and APA need. Pseudo-alignment alone produces none.
- `save_align_intermeds: true`: also writes the transcriptome BAMs and `samplesheets/samplesheet_with_bams.csv`.
- `skip_markduplicates: false`: duplicates are marked, not removed.

**Outputs used downstream**, under `outdir/star_salmon/`:
- `<sample>.markdup.sorted.bam` and `.bai`: input to APA and to rnasplice `genome_bam`.
- `<sample>.Aligned.toTranscriptome.out.bam`: input to rnasplice `transcriptome_bam`.
- `<sample>/` (Salmon `quant.sf`): input to rnasplice `salmon_results`.
- Gene and transcript count and TPM matrices: expression.
- `multiqc/`: review it before using any output (mapping rate, strandedness, gene-body coverage, duplication).

## 2 · nf-core/rnasplice 2.0.1 from the rnaseq BAMs

**What it is for.** rnasplice tests **differential** splicing between conditions in a contrast sheet. For splicing QTLs you need a per-sample phenotype instead: LeafCutter intron-cluster ratios (`leafcutter: true`) or PSI values, not the contrast results.

**Source and analyses.** The input type is set by `--source`:

| `source` | Samplesheet columns | Analyses it can run |
| --- | --- | --- |
| `genome_bam` (template default) | `sample,condition,genome_bam`; optional `strandedness` (default `unstranded`), `single_end` (default `false`) | rMATS, DEXSeq exon usage, edgeR exon usage, LeafCutter |
| `transcriptome_bam` | `sample,condition,genome_bam,transcriptome_bam` | DEXSeq DTU, SUPPA2 |
| `salmon_results` | `sample,condition,salmon` (the column name differs between the usage table and its example; check against the pipeline's schema) | DEXSeq DTU, SUPPA2 |

```csv
sample,condition,genome_bam,strandedness
S001,TUMOR,/path/to/results/rnaseq/star_salmon/S001.markdup.sorted.bam,reverse
S002,NORMAL,/path/to/results/rnaseq/star_salmon/S002.markdup.sorted.bam,reverse
```

**Contrast sheet:**
```csv
contrast,treatment,control
TUMOR_NORMAL,TUMOR,NORMAL
```

**Run**
```bash
nextflow run nf-core/rnasplice -r 2.0.1 -profile singularity \
  -params-file config/rnasplice.params.yaml -c /path/to/institution.config -resume
```

**Checks**
- **Strandedness and read type** can't be read from a BAM. Take them from the rnaseq run (MultiQC "Infer experiment" or `strandedness` in the rnaseq samplesheet output), not from memory.
- **`rmats_read_len`** must equal the read length; the default is 40. Set `miso_read_len` the same way if `sashimi_plot` is on.
- **Sample names** must be unique with BAM input. Lanes were already merged by rnaseq.
- **Transcript-level analyses** aren't available from `genome_bam`. The template switches them off; run rnasplice a second time with `source: transcriptome_bam` to get them.

## 3 · APA from the rnaseq BAMs

See [`APA/README.md`](APA/README.md). DaPars2 reads `star_salmon/<sample>.markdup.sorted.bam` and reports a PDUI per 3′UTR and sample.

The SLURM wrapper `APA/APA_dapars2_pipeline.sh` was revised in 2026-12. The revision fixes a sample-order bug that could assign sequencing depths to the wrong samples, so **outputs from the first version should be regenerated**. It is being developed into a Nextflow pipeline (working name rnaapa) with the aim of contributing it to nf-core; the APA README lays out the planned processes.

## Shared practices

- **One reference for all three steps:** the same FASTA and GTF (build and release) for rnaseq, rnasplice and APA. DaPars2's 3′UTR annotation is built from that GTF.
- **Pinned versions:** `-r 3.28.0`, `-r 2.0.1`, and DaPars2 at a recorded commit. Keep each run's `pipeline_info/` folder.
- **Samplesheets and data paths stay out of git:** commit templates with `/path/to/` placeholders only. Sample IDs in real samplesheets may be identifying; check your data-use agreement before committing them.
- **Batches:** run rnaseq per sequencing batch if needed, but quantify splicing and APA jointly where the method estimates parameters across samples (DaPars2 does), and model batch as a covariate downstream.

## Folder contents

```
01_molecular_profile_calling/
├── README.md                    ← you are here
├── config/
│   ├── rnaseq.params.yaml       nf-core/rnaseq 3.28.0 template
│   └── rnasplice.params.yaml    nf-core/rnasplice 2.0.1 template (genome_bam source)
└── APA/
    ├── README.md                DaPars2 workflow, fixes, rnaapa plan
    ├── APA_dapars2_pipeline.sh  SLURM wrapper (annotation → coverage/depth → DaPars2 per chr → merge)
    ├── sbatch.sh                launch record for the four batches
    ├── *_apa.csv                batch samplesheets (sample, BAM)
    └── DaPars2/                 third-party clone of 3UTR/DaPars2 (see APA/README.md)
```
