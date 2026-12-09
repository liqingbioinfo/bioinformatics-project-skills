#!/usr/bin/env Rscript [https://github.com/broadinstitute/gtex-pipeline/blob/master/qtl/README.md]

# conda activate peer
# 2023-10-02
# conda activate peer
# expression matrix must be n x e
# covs_pc_gender_age_num must be n x (5+1+1)
# -------------------------------------------
# SETUP
library(peer)
library(data.table)
library(dplyr)


# print usage
usage <- function() {
  cat(
    'usage: Rscript peer.R tissue_name
    author: Qing Li (liqingbioinfo@gmail.com)
    R version: 3.4+, 3.6.2 recommanded')
}

#Input tissue name
args <- commandArgs(trailingOnly=TRUE)
CTlist=c("ABS","CT","EE","GOB","TAC","TUF","STM")
CT <- CTlist[as.numeric(args[1])]

# Check input args
wk="/work/long_lab/qli/postdoc/MethExpr/Expr_CRC_ASIAN/hires54k_crc_asian_genes10k_SingleCellTPM_BulkTPM/"
#Read in expression matrices
mat <- as.data.frame(fread(paste0(wk, CT, '.10k.tpm.qn.invern.csv')))
row_num= dim(mat)[1]
col_num= dim(mat)[2]

mat_gene_expression <- as.matrix(mat[,4:col_num])
class(mat_gene_expression) <- 'numeric'

# set number of peer factors
## N < 150, use 15  PEERs, 150<=N<250, use 30 PEERs, N >=250 use 35 PEERs
if (ncol(mat_gene_expression) < 150) {
  NumPeerFactorS <- 15
} else if (ncol(mat_gene_expression) < 250) {
  NumPeerFactorS <- 30
} else if (ncol(mat_gene_expression) < 350) {
  NumPeerFactorS <- 45
}else{ # n >= 350
  NumPeerFactorS <- 60
}

print(paste0("Samples in ", CT, "is ", ncol(mat_gene_expression), ". PEER factors according to GTEx should be ", NumPeerFactorS))

## ----------------------------------------
#Load genotype PCs, age, gender
covs_age_sex_pc = as.data.frame(fread('//work/long_lab/qli/postdoc/MethExpr/Expr_CRC_ASIAN/381samples_used_364sample_cov.txt', header=TRUE))
covs_age_sex_pc_5_common=t(covs_age_sex_pc[covs_age_sex_pc$Sample %in% colnames(mat_gene_expression), c(2,3,5:9)])
colnames(covs_age_sex_pc_5_common)=colnames(mat_gene_expression)
class(covs_age_sex_pc_5_common)<-'numeric'

if(ncol(covs_age_sex_pc_5_common)==ncol(mat_gene_expression)){
  print("Successfully loaded genotype PCs, age and gender")
}else{
  print("Number of samples in covariates and gene expression does not match. Exit")
  stop()
}

#Correct PEER Factors
model <- PEER()
PEER_setPhenoMean(model, t(as.matrix(mat_gene_expression))) # transpose to n x e
PEER_setNk(model,NumPeerFactorS)
PEER_getNk(model)

#Correct gentoype PCs, age, gender
PEER_setCovariates(model, t(as.matrix(covs_age_sex_pc_5_common)))
PEER_update(model)

## ----------------------------------------
# Plots
pdf(paste0(wk, '/', CT, '.peer.diag.pdf'), width=6, height=8)
PEER_plotModel(model)
dev.off()

# Outputs
factors = t(PEER_getX(model))
weights = PEER_getW(model)
precision = PEER_getAlpha(model)

residuals = t(PEER_getResiduals(model)) # tranpose back to e x n
colnames(residuals) <- colnames(mat_gene_expression)
residuals_final = cbind(mat[,1:3],residuals)

output_filename=paste0(wk, CT, '.10k.tpm.qn.invern.afterpeer.csv')
fwrite(residuals_final, file=output_filename, row.names = FALSE, col.names = TRUE,sep=",",quote=FALSE)
print(paste0("PEER correction of PEER factors, gentoype PCs, age and gender is finished for ", CT))
