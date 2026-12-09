# Part 1 · Variant calling and genotyping

**Purpose.** Turn sequencing reads into quality-controlled variant calls (SNVs, indels, structural variants, copy-number variants and, where relevant, repeat expansions and HLA alleles) with established, versioned nf-core pipelines instead of ad-hoc scripts.

**Outputs feed:**
- **Part 2:** GWAS and statistical genetics on the called genotypes ([`../02_gwas_statistical_genetics/`](../02_gwas_statistical_genetics/))
- **Part 3:** annotation and gene prioritization of the variants ([`../03_annotation_prioritization/`](../03_annotation_prioritization/))

> **Prerequisite: familiarity with Nextflow and nf-core tools.** This part assumes you can run nf-core pipelines: install Nextflow and a container engine, use `-profile`, `-params-file`, `-c` and `-resume`, and read samplesheets and MultiQC reports. Details are in [M8 · Bioinformatics platform SOP · NextFlow_SOP](../../M8_BioinfoPlateformSOP/NextFlow_SOP/), which currently holds command notes for running nf-core pipelines (test profiles, Singularity, custom configs).

## 1. Choose a pipeline

The pipelines below were checked on nf-co.re in December 2026; versions and tool lists come from each pipeline's page. Only **nf-core/sarek** has configs in this repository. For the others, only the selection is documented, and they haven't been run here.

| Data and goal | Pipeline (version) | Main tools |
| --- | --- | --- |
| Short-read WGS/WES: germline or somatic SNV/indel, SV, CNV, joint germline genotyping | [**nf-core/sarek**](https://nf-co.re/sarek/3.12.0) 3.12.0 · *configs here* | BWA-MEM / BWA-MEM2 / DragMap alignment; HaplotypeCaller, DeepVariant, FreeBayes, mpileup (germline); Mutect2, Strelka2, DeepSomatic (somatic); Manta, TIDDIT (SV); CNVkit, ASCAT, Control-FREEC (CNV); VEP, snpEff, bcftools annotate |
| Short-read WGS/WES for rare disease: SNV, SV, CNV, repeat expansions, mitochondria, ranking | [**nf-core/raredisease**](https://nf-co.re/raredisease) 4.0.0 | BWA-MEM2 / BWA / Sentieon alignment; DeepVariant or Sentieon DNAscope; Manta, TIDDIT; CNVnator, GATK GermlineCNVCaller; ExpansionHunter + Stranger; GATK mitochondrial workflow; VEP, vcfanno, CADD, SVDB; GENMOD ranking. Starts from FASTQ, BAM/CRAM or VCF; paired-end Illumina only |
| Long-read WGS (ONT or PacBio): SV-focused rare disease | [**nf-core/longraredisease**](https://nf-co.re/longraredisease) 1.0.0 | Sniffles, CuteSV, SVIM merged with JASMINE; LongPhase phasing; AnnotSV. Optional: Clair3/DeepVariant SNVs, Spectre/HiFiCNV CNVs, Straglr STRs, Modkit methylation |
| PacBio HiFi WGS: integrated variant analysis | [**nf-core/pacvar**](https://nf-co.re/pacvar) 1.1.0 | pbmm2 alignment; DeepVariant (default) or HaplotypeCaller; sawfish (default) or pbsv SVs; HiFiCNV; HiPhase; TRGT repeat genotyping; VEP |
| HLA allele typing from WGS, WES or RNA-seq | [**nf-core/hlatyping**](https://nf-co.re/hlatyping) 2.2.0 | OptiType (class I); HLA-HD (class I + II, optional, needs a local installation). FASTQ or BAM input |
| Benchmarking callers against a truth set (e.g. GIAB, SEQC2) | [**nf-core/variantbenchmarking**](https://nf-co.re/variantbenchmarking) 1.6.1 | RTG vcfeval, hap.py, som.py (small variants); Truvari, SVanalyzer (SV); Truvari, Wittyer (CNV). Somatic benchmarking is supported for small variants only |

**How to choose**
- **Population or cohort studies** (this module's GWAS and QTL work): **sarek**, with joint germline genotyping across samples.
- **Clinical or rare-disease interpretation:** **raredisease** for short reads, or **longraredisease** for long reads. Their ranking (GENMOD) and repeat-expansion calling don't belong in a GWAS workflow.
- **PacBio HiFi:** **pacvar**.
- **HLA alleles:** **hlatyping**. It isn't genome-wide genotyping and doesn't replace joint calling.
- **Before trusting any calls,** run **variantbenchmarking** on a truth-set sample (e.g. GIAB HG002) processed through the same pipeline. Compare callers on precision and recall rather than on call counts.

"Genotyping" means different things in these pipelines: joint germline calling (sarek), repeat genotyping (pacvar, raredisease), HLA typing (hlatyping) and trio analysis (longraredisease). They're not interchangeable.

## 2. Run nf-core/sarek (configs in this folder)

| Analysis | Config | sarek `tools` | Notes |
| --- | --- | --- | --- |
| Germline SNV/indel + SV | [`config/sarek_germline.params.yaml`](config/sarek_germline.params.yaml) | `haplotypecaller,deepvariant,manta,tiddit` | `joint_germline: true` jointly genotypes HaplotypeCaller calls across samples. DeepVariant is germline only |
| Somatic tumor–normal SNV/indel + SV | [`config/sarek_somatic_pair.params.yaml`](config/sarek_somatic_pair.params.yaml) | `mutect2,strelka,manta` | Tumor and normal are paired by a shared `patient` ID. Manta's candidate indels feed Strelka2 |
| Consequence + gnomAD annotation | [`../03_annotation_prioritization/variant_annotation/config/sarek_annotate.params.yaml`](../03_annotation_prioritization/variant_annotation/config/sarek_annotate.params.yaml) | `vep,bcfann` | Documented in Part 3 |

The configs were checked against the sarek **3.12.0** parameter schema (`nextflow_schema.json`): every key exists and every `tools` value is allowed. They're templates; no sarek run is recorded here.

**Steps and checkpoints (as run by sarek)**
1. **Input check.** The samplesheet is validated against sarek's schema before any job starts.
2. **Read QC and alignment.** FastQC, then BWA-MEM to GRCh38 (`genome: GATK.GRCh38`).
3. **Duplicate marking and BQSR.** GATK MarkDuplicates and base-quality recalibration with the GATK-bundle dbSNP and known indels.
4. **Alignment QC.** samtools stats and mosdepth. Check coverage against the design (WGS or exome) before reading any calls.
5. **Variant calling** with the configured tools.
6. **MultiQC report.** Review it before using any VCF downstream.

**Samplesheet.** `patient` and `sample` are required; `lane`, `fastq_1` and `fastq_2` are needed when starting from FASTQ. `status` is `0` for normal and `1` for tumor (all `0` for germline runs). Samplesheets aren't committed (`*.csv` is git-ignored).

```csv
patient,sex,status,sample,lane,fastq_1,fastq_2
P001,XX,0,P001_normal,L001,/path/to/P001_N_R1.fastq.gz,/path/to/P001_N_R2.fastq.gz
P001,XX,1,P001_tumor,L001,/path/to/P001_T_R1.fastq.gz,/path/to/P001_T_R2.fastq.gz
```

**Run**

```bash
# 1. smoke-test the installation on sarek's bundled test data
nextflow run nf-core/sarek -r 3.12.0 -profile test,singularity --outdir results_test
# 2. real run: pin the version; resource and cluster settings go in -c, not in the params file
nextflow run nf-core/sarek -r 3.12.0 -profile singularity \
  -params-file config/sarek_germline.params.yaml -c /path/to/accre.config -resume
```

The same pattern (`-r <version> -params-file <yaml>`) applies to the other nf-core pipelines above.

**Dependencies:** Nextflow, plus Singularity/Apptainer or Docker. Each pipeline fetches its own tool containers.

**Outputs** in `outdir`:
- `preprocessing/`: recalibrated CRAMs
- `variant_calling/<tool>/<sample>/`: VCFs per caller
- `reports/`: samtools, mosdepth and others
- `multiqc/`
- `csv/`: samplesheets for restarting from a later step

See sarek's [output docs](https://nf-co.re/sarek/3.12.0/docs/output).

## 3. Caveats

- **Callers disagree,** especially on indels and SVs. Agreement is supporting evidence, not truth. Short-read SV calls need orthogonal confirmation; long reads resolve many of them.
- **Tumor-only calling** gives many germline false positives. The somatic template assumes matched pairs.
- **Exome or panel data** needs `wes: true` and the capture BED in `intervals`. Without them, coverage QC and CNV calls are meaningless.
- **One build throughout.** The GATK bundle is GRCh38. Downstream GWAS, QTL and annotation resources must use the same build (Part 2, build handling).
