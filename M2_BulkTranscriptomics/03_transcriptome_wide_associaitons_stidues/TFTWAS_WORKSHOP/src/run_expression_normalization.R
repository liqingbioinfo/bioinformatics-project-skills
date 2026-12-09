# conda activate beforetwas

library("data.table")
library("tidyverse")
library("stringr")
library("preprocessCore")

# subjects of European-ancestry
pheno <- fread("./TFTWAS_WORKSHOP/expression/phs000424.v8.pht002742.v8.p2.c1.GTEx_Subject_Phenotypes.GRU.txt",header=F)
pheno <- data.frame(pheno)
colnames(pheno) <- pheno[2,]
pheno <- pheno[-c(1,2),]
table(pheno$RACE,useNA = "ifany")
pheno_eur <- pheno[pheno$RACE==3,] #3== european
pheno_eur <- pheno_eur[,c(2,4,5)]


# European samples with RNA-seq data
attr <- fread("./TFTWAS_WORKSHOP/expression/phs000424.v8.pht002743.v8.p2.c1.GTEx_Sample_Attributes.GRU.txt",header=F)
attr <- data.frame(attr)
colnames(attr) <- attr[2,]
attr <- attr[-c(1,2),]
attr[1:5,1:10]
dim(attr)
table(attr$SMAFRZE,useNA = "ifany")  
attr2 <- attr[attr$SMAFRZE=="RNASEQ",] # RNA-seq
attr_colon <- attr2[attr2$SMTSD=="Colon - Transverse",c("SAMPID","SMTSD")]
attr_colon$SUBJID <- gsub("(GTEX-\\S+)-\\d+-\\S+","\\1",attr_colon$SAMPID,perl=T)

# merge - get European samples RNA-seq
colon_eur_rnaseq <- merge(pheno_eur,attr_colon,by="SUBJID",all=F)

# subjects with WGS data (genotype)
attr3 <- attr[attr$SMAFRZE=="WGS",]
attr3_colon <- attr3[attr3$SMTSD=="Whole Blood",c("SAMPID","SMTSD")]
subject_wgs <- gsub("(GTEX-\\S+)-\\d+-\\S+","\\1",attr3_colon$SAMPID,perl=T)

# exprssion
tpm <- as.data.frame(fread("./TFTWAS_WORKSHOP/expression/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct",header=T,sep="\t"))
colnames(tpm) <- str_replace_all(colnames(tpm),"\\.","-")


count <- as.data.frame(fread("./TFTWAS_WORKSHOP/expression/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct",header=T,sep="\t"))
colnames(count) <- str_replace_all(colnames(count),"\\.","-")


# get expression data in colon - transvers subjects with RNA-seq data and WGS
tpm_colon <- tpm[,colnames(tpm) %in% colon_eur_rnaseq$SAMPID]
colnames(tpm_colon) <- gsub("(GTEX-\\S+)-\\d+-\\S+","\\1",colnames(tpm_colon),perl=T)
tpm_colon <- tpm_colon[,colnames(tpm_colon) %in% subject_wgs]
row.names(tpm_colon) <- str_replace_all(tpm[,1],"\\.","")

count_colon <- count[,colnames(count) %in% colon_eur_rnaseq$SAMPID]
colnames(count_colon) <- gsub("(GTEX-\\S+)-\\d+-\\S+","\\1",colnames(count_colon),perl=T)
count_colon <- count_colon[,colnames(count_colon) %in% subject_wgs]
row.names(count_colon) <- str_replace_all(count[,1],"\\.","")


# filtered genes
# genes were selected based on expression thresholds of 0.1 TPM in 20% of samples and 6 reads (unnormalized) in 20% of samples;

tpmno <- apply(tpm_colon, 1, function(x) length(which(x > 0.1)))
countno <- apply(count_colon, 1, function(x) length(which(x > 6)))

tpm_temp <- tpm_colon[which(tpmno > ncol(tpm_colon)*0.2),]
count_temp <- count_colon[which(countno > ncol(count_colon)*0.2),]
gene_selected <- intersect(row.names(tpm_temp),row.names(count_temp))

# final gene expression in colon tissues
# 285 samples
exp_colon <- tpm_colon[rownames(tpm_colon) %in% gene_selected,]
dim(exp_colon)
write.table(exp_colon,"./TFTWAS_WORKSHOP/expression/GTEx_Colon_Transverse_expression.txt_02092023",quote=F,sep="\t")

# quantile normalization for expression data
exp_colon_qn <- normalize.quantiles(as.matrix(exp_colon))
colnames(exp_colon_qn) <- colnames(exp_colon)
rownames(exp_colon_qn) <- rownames(exp_colon)
exp_colon_qn <- exp_colon_qn[,order(colnames(exp_colon_qn))]
write.table(exp_colon_qn,"./TFTWAS_WORKSHOP/expression/GTEx_Colon_Transverse_expression.txt_QN_02092023",quote=F,sep="\t")

# inverse normalization
exp_colon_qn_inverse <- apply(exp_colon_qn, 1, function(x){qnorm( rank(x,ties.method="r") / (length(x)+1) )})
write.table(exp_colon_qn_inverse,"./TFTWAS_WORKSHOP/expression/GTEx_Colon_Transverse_expression.txt_QN_inverse_02092023",quote=F,sep="\t")

# covariates
cov <- read.table("./TFTWAS_WORKSHOP/expression/Colon_Transverse.v8.covariates.txt",header=T)
cov <- as.data.frame(t(cov))
colnames(cov) <- as.character(unlist(cov[1,]))
cov <- cov[-1,]
row.names(cov) <- gsub("GTEX\\.(\\S+)","GTEX-\\1",row.names(cov),perl=T)
cov <- cov[,c(1:5,67)]
cov2 <- merge(colon_eur_rnaseq,cov,by.x="SUBJID",by.y=0,all=F)
# cov for subjects in expression matrix
cov2 <- cov2[cov2$SUBJID %in% colnames(exp_colon),]

cov2$SEX <- as.numeric(as.character(cov2$SEX))
cov2$AGE <- as.numeric(as.character(cov2$AGE))
cov2$PC1 <- as.numeric(as.character(cov2$PC1))
cov2$PC2 <- as.numeric(as.character(cov2$PC2))
cov2$PC3 <- as.numeric(as.character(cov2$PC3))
cov2$PC4 <- as.numeric(as.character(cov2$PC4))
cov2$PC5 <- as.numeric(as.character(cov2$PC5))
cov2$platform <- as.numeric(as.character(cov2$platform))
row.names(cov2) <- cov2[,1]
cov2 <- cov2[,-c(1,4,5)]
cov2 <- cov2[order(row.names(cov2)),]
write.table(cov2,"./TFTWAS_WORKSHOP/expression/GTEx_Colon_Transverse_cov.txt_02092023",quote=F,sep="\t")
