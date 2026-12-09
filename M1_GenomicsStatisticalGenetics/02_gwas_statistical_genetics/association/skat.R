library('SKAT')
library('data.table')
args=commandArgs(trailingOnly=TRUE)
cur_chrom=args[1]
folder=args[2]
k=fread("super_csv_adj12tt.hIBS.kinf",header=FALSE,sep="\t")
k_matrix=matrix(unlist(k), ncol = dim(k)[2], byrow = TRUE)
setwd(paste('/work/long_lab/qli/MSSNG/SKAT/chr', cur_chrom, folder, sep = "/"))  # fixed 2026-12: was 'setwd=(...)', which assigned a variable instead of changing directory
Generate_SSD_SetID("plink.bed","plink.bim","plink.fam","plink.setid","plink.ssd","plink.info")
FAM <- Read_Plink_FAM("plink.fam", Is.binary = FALSE)
y <- FAM$Phenotype
obj <- SKAT_NULL_emmaX(y ~ 1, K=k_matrix, out_type = "D")
SSD.INFO <- Open_SSD("plink.ssd", "plink.info") #bed 
res_no_weight <-SKAT.SSD.All(SSD.INFO, obj ) #计算
ss <- paste("kinship",toString(res_no_weight$results$P.value),  sep = "\t")
write(ss ,"result.kin.txt")


#####

k_matrix=matrix(unlist(k), ncol = dim(k)[2], byrow = TRUE)
obj<-SKAT_NULL_emmaX(y ~ 1, K=k_matrix)

SSD.INFO <- Open_SSD("plink.ssd", "plink.info") #bed 
res_no_weight <-SKAT.SSD.All(SSD.INFO, obj ) #计算
ss <- paste("no weights",toString(res_no_weight$results$P.value),  sep = "\t")
write(ss ,"result.txt")