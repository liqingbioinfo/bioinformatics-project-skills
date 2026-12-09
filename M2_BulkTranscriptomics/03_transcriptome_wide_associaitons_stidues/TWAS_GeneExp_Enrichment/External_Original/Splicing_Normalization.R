# run in conda env r4-base
library(dplyr)
library(tidyverse)
library(data.table)
library(preprocessCore)

setwd("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC-TWAS/update06302021/Splice")

# splicing
splice_file="/home/ec2-user/project1/chenzs/crctwas/UVA_CRC-TWAS/update06302021/Splice/UVA.leafcutter.bed.gz"
splice <- read.table(gzfile(splice_file),header=T,comment="")
splice2 <- splice[,-c(1:3)]
row.names(splice2) <- splice2[,1]
splice2 <- splice2[,-1]

# quantile normalization for expression data (tpm), Gene x Samples
splice2_qn <- normalize.quantiles(as.matrix(splice2))
colnames(splice2_qn) <- colnames(splice2)
rownames(splice2_qn) <- rownames(splice2)
# inverse normalization
splice2_qn_inverse <- apply(splice2_qn, 1, function(x){qnorm( rank(x,ties.method="r") / (length(x)+1) )})

write.table(splice2_qn_inverse,"/home/ec2-user/project1/chenzs/crctwas/UVA_CRC-TWAS/update06302021/Splice/UVA.leafcutter.bed.quantile_norm.txt_01032023",quote=F)


