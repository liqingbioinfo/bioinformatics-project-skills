#!/bin/bash

cd "/data/sbcs/GuoLab/backup/liq17/biosoft/nextflow_tutorials/handson_projects"

'''
HPC: nextflow run main.nf -profile singularity
export NXF_SINGULARITY_ENABLED=true
'''

##2. 

git clone --single-branch --branch eager https://github.com/nf-core/test-datasets.git test-datasets

nextflow run nf-core/eager -r 2.5.2 \
-profile singularity nf-core/eager:2.5.2 \
--max_cpus 2 \
--max_memory 6.GB \
--genome false \ 
--fasta test-datasets/reference/Mammoth/Mammoth_MT_Krause.fasta \
--input test-datasets/testdata/Mammoth/mammoth_design_fastq.tsv


nextflow run nf-core/eager -r 2.5.2 -c my_computer.config\
--genome false \
--fasta test-datasets/reference/Mammoth/Mammoth_MT_Krause.fasta \
--input test-datasets/testdata/Mammoth/mammoth_design_fastq.tsv

#check the config for singularity using bash | can also be seen on github [.nextflow.config]
# process {
    # withLabel: 'low' {
        # cpus = 2
        # memory = 4.GB
    # }
# }
nextflow config nf-core/rnaseq -profile singularity

nextflow pull nf-core/rnaseq

nextflow run nf-core/rnaseq -profile test,singularity

SAMPLESHEET="AA_rna_samplesheet.csv"
OUTDIR="AA_1sample_v2"
GTF="Homo_sapiens.GRCh38.114.gtf.gz"
FASTA="Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz"
nextflow run nf-core/rnaseq --input ${SAMPLESHEET} --outdir ${OUTDIR} --gtf ${GTF} --fasta ${FASTA} -profile singularity

##In case the cpu is not sufficient
nextflow run nf-core/rnaseq --input ${SAMPLESHEET} --outdir ${OUTDIR} --gtf ${GTF} --fasta ${FASTA} -profile singularity -process.cpus 4 -resume




nextflow run nf-core/methylseq -profile docker --input 'input_data/*.fastq.gz' --outdir myproj/results --genome GRCh38


##3. https://figshare.com/articles/presentation/Bytesize_3_Pipeline_Structure_Walkthrough/14160677/1?file=26690906


.nextflow.log
.nextflow.config

