#!/usr/bin/env python
# coding: utf-8

import pandas as pd
import numpy as np
import random
import matplotlib.pyplot as plt
import re
from pandas_plink import read_plink1_bin
from pandas_plink import write_plink1_bin
import os
import qtl

#2024-04-07
#For document code and process for proceeding gene expression


#### Starts from counts/tpm files to TWAS modle building expression


###1 Counts to TPMs 

# 1) GTEx: rnaseqnorm.py

# 2) Qing's script
'''
The "1" values in the expression matrix txt files are genes with insufficient
evidence of expression (these genes are either not expressed or have inadequate
statistical power to be imputed).
count files are based on 100. Div 100 to be the real counts. 
''' 
ex=pd.read_csv("/work/long_lab/qli/ref/gencode/gencode.v26.annotation.exon.gene.size.GeneSymbol.csv")
ex.rename(columns={"genename":"GeneSymbol","exonic.gene.sizes":"Length"},inplace=True)
wk="/work/long_lab/qli/postdoc/MethExpr/Expr_CRC/CIBERSORT_SixCellType_Expr/CellTypes_56k_raw_data/"
CTlist=["ABS","CT","EE","GOB","STM","TAC","TUF"]
for i in range(len(CTlist)):
    CT=CTlist[i]
    CT_df = pd.read_csv(wk+CT+".10k.count.csv")
    CT_df_len = pd.merge(ex[["GeneSymbol","Name","exonic.gene.sizes"]],CT_df,on="GeneSymbol",how="right")
    CT_df_len = CT_df_len.dropna(subset=["Length"])
    
    CT_df_len_count=CT_df_len.iloc[:,3:]/1e6
    samples=list(CT_df_len_count.columns[1:])
    tpm=qtl.norm.read_counts2tpm(CT_df_len_count,samples)
    
    tpm_norm.iloc[:, 3:]=tpm_norm.iloc[:, 3:].round(4)
    tpm_norm.dropna().to_csv(wk+CT+".10k.tpm.csv",index=False)


###2 TPM quantile and inverse normalization (bring Exp to the same Distribution)
#https://github.com/broadinstitute/gtex-pipeline/blob/master/qtl/src/eqtl_prepare_expression.py
##https://github.com/broadinstitute/pyqtl/qtl

import qtl.norm
CTlist=["ABS","CT","EE","GOB","STM","TAC","TUF"]
sample_frac_threshold=0.2
count_threshold=6
tpm_threshold=0.1

for i in range(7):
    CT=CTlist[i]
    counts_df=pd.read_csv(wk+CT+".count.csv")
    tpm_df =pd.read_csv(wk+CT+".tpm.csv")
    tpm_df = tpm_df.drop_duplicates(subset=["GeneSymbol"]) 
    counts_df=counts_df[counts_df["GeneSymbol"].isin(set(tpm_df["GeneSymbol"]))]
    tpm_df=tpm_df[tpm_df["GeneSymbol"].isin(set(counts_df["GeneSymbol"]))]
    tpm_df = tpm_df.reset_index()
    tpm_df = tpm_df.drop(columns=["index"])
    
    counts_df = counts_df.reset_index()
    counts_df = counts_df.drop(columns=["index"])
    
    print(tpm_df.shape)
    print(counts_df.shape)

    # expression thresholds, drop genes
    ns = tpm_df.iloc[:,3:].shape[1]
    mask = (
        (np.sum(tpm_df.iloc[:,3:] >= tpm_threshold, axis=1) >= sample_frac_threshold * ns) &
        (np.sum(counts_df.iloc[:,3:].div(100) >= count_threshold, axis=1) >= sample_frac_threshold * ns)
    ).values
    
    to_qn_df = tpm_df.loc[mask]
    qn_df = qtl.norm.normalize_quantiles(to_qn_df.iloc[:,3:])
    norm_df = qtl.norm.inverse_normal_transform(qn_df)
    to_peer = pd.concat([to_qn_df.iloc[:,:3],norm_df], axis=1)
    to_peer.to_csv(wk+CT+".tpm.qn.invern.csv",index=False)


###3 Peer correction [D:\GitHub\ProjectsDataCodeAvailability\TWAS/QL_PEER.R]


###4 Inverse Norm after peer
import qtl.norm
CTlist=["ABS","CT","EE","GOB","TAC","TUF","STM"]
i=6
CT=CTlist[i]
after_peer=pd.read_csv("/work/long_lab/qli/postdoc/MethExpr/Expr_CRC/CIBERSORT_SixCellType_Expr/CellTypes_56k_raw_data/"+CT+".tpm.qn.invern.afterpeer.csv")
after_peer_inverse = qtl.norm.inverse_normal_transform(after_peer.iloc[:,3:])
pd.concat([after_peer.iloc[:,:3],after_peer_inverse],axis=1).to_csv("/work/long_lab/qli/postdoc/MethExpr/Expr_CRC/CIBERSORT_SixCellType_Expr/CellTypes_56k_raw_data/"+CT+".tpm.qn.invern.afterpeer.invern.csv",index=False)


# ### Starts from fastq files To abundance.tsv  [DE analyses]


#!/bin/bash

# |-1. Be clear about your inputs and outputs
# |-2. Install softwares 
# |--2.1. Transcript-level quantification
# |--2.2. Differential expression
# |-3. Run pipelines 
# |--3.1. Transcript-level quantification
# |--3.2. Differential expression

#Set up work dir and create the dir if it does not exist
wk_root='/work/long_lab/qli/RNA_CHIP_seq/schilds/'
wk_tools=${wk_root}'tools'
wk_ref=${wk_root}'ref'
wk_scripts=${wk_root}'scripts'
wk_data=${wk_root}'merged_data'
wk_res=${wk_root}'res'
[[ -d ${wk_tools} ]] || mkdir -p ${wk_tools}
[[ -d ${wk_ref} ]] || mkdir -p ${wk_ref} 
[[ -d ${wk_scripts} ]] || mkdir -p ${wk_scripts} 
[[ -d ${wk_data} ]] || mkdir -p ${wk_data} 
[[ -d ${wk_res} ]] || mkdir -p ${wk_res} 

:<<!
# |--2.1
#Fastqc
cd ${wk_tools} 
wget http://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v0.11.9.zip
unzip fastqc_v0.11.9.zip
cd FastQC/
chmod 755 fastqc

#MultiQC
cd ${wk_tools} 
pip3 install --user multiqc
python3 -m multiqc .

#kallisto
cd ${wk_tools} 
wget https://github.com/pachterlab/kallisto/releases/download/v0.46.1/kallisto_linux-v0.46.1.tar.gz
tar -xvzf kallisto_linux-v0.46.1.tar.gz 


# |--3.1
#download NCBI transcriptome reference and make index
cd ${wk_ref}
#================Alternative reference genome that may be useful, but not for Dr. Childs' project
# wget ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_other/Danio_rerio/reference/GCF_000002035.6_GRCz11/GCF_000002035.6_GRCz11_rna.fna.gz
# gzip -cd GCF_000002035.6_GRCz11_rna.fna.gz > GRCz11.ncbi.refMrna.fa
# #make index
# ${wk_tools}/kallisto/kallisto index -i GRCz11.refMrna GRCz11.refMrna.fa
# #download cDNA reference from ENSEMBL
# wget http://ftp.ensembl.org/pub/release-103/fasta/danio_rerio/cdna/Danio_rerio.GRCz11.cdna.all.fa.gz
# gzip -cd Danio_rerio.GRCz11.cdna.all.fa.gz > GRCz11.ensembl.refMrna.fa
# ${wk_tools}/kallisto/kallisto index -i GRCz11.ensembl.refMrna GRCz11.ensembl.refMrna.fa
#=============================================

#dowload transcript reference from https://galaxyweb.umassmed.edu/pub/dnext_data/genome_data/zebrafish/GRCz11/refseq_v4.3.2/RSEM_ref_STAR/ 
#[we use this reference fasta as Dr. Childs mentioned The best genome to use for reference is a recently published one from Nathan Lawson that has improved annotation of ENSEMBL transcripts.
#First go to https://www.umassmed.edu/lawson-lab/reagents/zebrafish-transcriptome/ -> click on star or rsem indices for v4.3.2 -> https://galaxyweb.umassmed.edu/pub/dnext_data/genome_data/zebrafish/GRCz11/refseq_v4.3.2/RSEM_ref_STAR/
wget https://galaxyweb.umassmed.edu/pub/dnext_data/genome_data/zebrafish/GRCz11/refseq_v4.3.2/RSEM_ref_STAR/genome.transcripts.fa 
${wk_tools}/kallisto/kallisto index -i genome.transcripts genome.transcripts.fa

#3.1.1: QC
cd ${wk_root}
for i in {09..24}; do
sbatch -o S${i}_qc.out -e S${i}_qc.err --export sid=S${i},toolsdir=${wk_tools},indir=${wk_data},outdir=${wk_res} ${wk_scripts}/qc.sh 
done

get_ipython().system('')
#3.1.2: Transcript-level quantification
for i in {09..24}; do
sbatch -o S${i}_ka.out -e S${i}_ka.err --export sid=S${i},indir=${wk_data},outdir=${wk_res},refdir=${wk_ref},wk_tools=${wk_tools} ${wk_scripts}/kallisto_ensembl_zebrafish_PE.sh 
done

# |--3.1
Rscript sleuth.R

#qc.sh
module load java
${toolsdir}/fastqc --noextract -o ${outdir}  ${indir}/${sid}_R1.fastq.gz
${toolsdir}/fastqc --noextract -o ${outdir}  ${indir}/${sid}_R2.fastq.gz
#kallisto_ensembl_zebrafish_PE.sh
path="/work/qingrunzhang_lab/dbs/kallisto/zebrafish/Ensemble/"
kallisto index -i ${path}GRCz11.refMrna  ${path}GRCz11.refMrna.fa 

ref=${refdir}/GRCz11.ensembl.refMrna
${wk_tools}/kallisto/kallisto quant -i $ref -o ${outdir}${sid}.kallisto --bias -t 2 -b 30 ${indir}/${sid}_R1.fastq.gz ${indir}/${sid}_R2.fastq.gz


#sleuth.R

#Volcano plots
#BiocManager::install(c("plotly"))
library("plotly")
args=commandArgs(T)
diff_df <- read.csv(file = args[1],sep=",",header=TRUE) #"P1_STAR_DESeq2_mid_yw_sig_res.csv"
#print(colnames(diff_df))
diff_df["group"] <- "NotSignificant"
diff_df[which(diff_df['padj'] < 0.05 & abs(diff_df['log2FoldChange']) < 1 ),"group"] <- "Significant"
diff_df[which(diff_df['padj'] > 0.05 & abs(diff_df['log2FoldChange']) > 1 ),"group"] <- "FoldChange"
diff_df[which(diff_df['padj'] < 0.05 & abs(diff_df['log2FoldChange']) > 1 ),"group"] <- "Significant&FoldChange"

top_peaks = with(diff_df, diff_df$group=="Significant&FoldChange")
diff_df["top_peaks"]<-top_peaks
a <- list()

for (i in seq_len(nrow(diff_df))) {
  m <- diff_df[i, ]
  if(m[["top_peaks"]]==TRUE){
  	a[[i]] <- list(
    x = m[["log2FoldChange"]],
    y = -log10(m[["padj"]]),
    text = m[["X"]],
    xref = "x",
    yref = "y",
    showarrow = TRUE,
    arrowhead = 0.5,
    ax = 10,
    ay = -20
  )}
}

p <- plot_ly(data = diff_df, type="scatter", x = diff_df$log2FoldChange, y = -log10(diff_df$padj), text = diff_df$X, mode = "markers", color = diff_df$group) %>% 
  layout(title ="Volcano Plot") %>%
  layout(annotations = a)

htmlwidgets::saveWidget(p, file = paste(args[1],"vol","html",sep=".")) 

