# conda env imlabtools
library(dplyr)
library(peer)
library(data.table)

# covariates
anno_file ="/home/ec2-user/project1/chenzs/UVA_CRC_RNA-seq/annotation/ann.tsv"
pca_file="/home/ec2-user/project1/chenzs/crctwas/UVA_CRC_RNA-seq/genotype/pca/463samples_pruned_merge.pca.eigenvec"
anno <- read.table(anno_file,header=T,stringsAsFactors=F,sep="\t")
anno <- anno[anno$race %in% "White",][,c(2,3,4,14,15)]
pca <- read.table(pca_file,header=F,stringsAsFactors=F,sep=" ")
pca <- pca[,c(1,3:7)]
names(pca) <- c("VMID","pc1","pc2","pc3","pc4","pc5")
cov <- merge(anno,pca,by="VMID")
row.names(cov) <- cov[,1]
cov <- cov[,-1]

table(cov$gender)
cov[cov$gender %in% "Male",]$gender <- 1
cov[cov$gender %in% "Female",]$gender <- 2
cov$gender <- as.numeric(cov$gender)

table(cov$loc_pref)
cov[cov$loc_pref %in% "left",]$loc_pref <- 1
cov[cov$loc_pref %in% "right",]$loc_pref <- 2
cov[cov$loc_pref %in% "transverse",]$loc_pref <- 3
cov$loc_pref <- as.numeric(cov$loc_pref)

table(cov$batch_maj)
cov[cov$batch_maj %in% "batch1",]$batch_maj <- 1
cov[cov$batch_maj %in% "batch4",]$batch_maj <- 4
cov[cov$batch_maj %in% "batch5",]$batch_maj <- 5
cov[cov$batch_maj %in% "batch6",]$batch_maj <- 6
cov[cov$batch_maj %in% "batch7",]$batch_maj <- 7
cov[cov$batch_maj %in% "batch8",]$batch_maj <- 8
cov$batch_maj <- as.numeric(cov$batch_maj)

#Remember to cast the covariates as a matrix!
cov <- as.matrix(cov)
dim(cov)

# splicing (qn -> inverse)
splicing  <- as.matrix(fread("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC-TWAS/update06302021/Splice/UVA.leafcutter.bed.quantile_norm.txt_01032023"),rownames=1)
dim(splicing)

# run peer 
model=PEER()
PEER_setPhenoMean(model,splicing)
PEER_setCovariates(model,cov)
PEER_setNk(model,60)
PEER_update(model)
PEER_getNk(model)
factor=PEER_getX(model)
dim(factor)
# 423 69
residuals = PEER_getResiduals(model)

rownames(residuals) <- rownames(splicing)
colnames(residuals) <- colnames(splicing)

residuals_update <- apply(residuals, 2, function(x) {qnorm( rank(x,ties.method="r") / (length(x)+1)  )})

write.table(residuals_update, file = "/home/ec2-user/project1/chenzs/crctwas/UVA_CRC-TWAS/update06302021/Splice/UVA.leafcutter.bed.quantile_norm.txt_PEER_inverse.txt_01032023",row.names=T, quote=F,sep = '\t')
