library(circlize)
library(data.table)
set.seed(2023-03-28)

#==================Prepare Data================================
# gwas_data_count=fread("E:/PHD/Projects/AA_Circos/SNP_INDEL_count_50000.csv",sep=",") 
# # SNP track 1
# srow=nrow(gwas_data_count)
# bed1=gwas_data_count[1:srow, 1]
# bed1=cbind(bed1,gwas_data_count$START)
# bed1=cbind(bed1,gwas_data_count$END)
# bed1=cbind(bed1,gwas_data_count$NUM_SNPS_COUNT)
# colnames(bed1) <- c("CHR","START","END","NUM_SNPS_COUNT")
# saveRDS(bed1, "E:/PHD/Projects/AA_Circos/SNP_counts.rds")
# 
# # SNP track 2
# srow=nrow(gwas_data_count)
# bed2=gwas_data_count[1:srow, 1]
# bed2=cbind(bed2,gwas_data_count$START)
# bed2=cbind(bed2,gwas_data_count$END)
# bed2=cbind(bed2,gwas_data_count$NUM_INDELS_COUNT)
# colnames(bed2) <- c("CHR","START","END","NUM_INDELS_COUNT")
# saveRDS(bed2, "E:/PHD/Projects/AA_Circos/INDELs_counts.rds")
# 
# 
# gwas_data_count=fread("E:/PHD/Projects/AA_Circos/SNP_INDEL_count_500000.caseonly.csv",sep=",") 
# # SNP track 3
# srow=nrow(gwas_data_count)
# bed3=gwas_data_count[1:srow, 1]
# bed3=cbind(bed3,gwas_data_count$START)
# bed3=cbind(bed3,gwas_data_count$END)
# bed3=cbind(bed3,gwas_data_count$NUM_SNPS_COUNT)
# colnames(bed3) <- c("CHR","START","END","NUM_SNPS_COUNT")
# saveRDS(bed3, "E:/PHD/Projects/AA_Circos/SNP_counts_caseonly.rds")
# 
# # SNP track 4
# srow=nrow(gwas_data_count)
# bed4=gwas_data_count[1:srow, 1]
# bed4=cbind(bed4,gwas_data_count$START)
# bed4=cbind(bed4,gwas_data_count$END)
# bed4=cbind(bed4,gwas_data_count$NUM_INDELS_COUNT)
# colnames(bed4) <- c("CHR","START","END","NUM_INDELS_COUNT")
# saveRDS(bed4, "E:/PHD/Projects/AA_Circos/INDELs_counts_caseonly.rds")


#==================Plot Circos================================
h=0.15
circos.clear()
circos.par("start.degree" = 90)
circos.par("gap.degree" = rep(c(2), 23))
circos.initializeWithIdeogram(chromosome.index = paste0("chr", c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,"X")),species = "hg38")

bed1=readRDS(file="E:/PHD/Projects/AA_Circos/SNP_counts.rds")
circos.genomicTrack(bed1, track.height = h, bg.border = FALSE,
                    panel.fun = function(region, value,...) {
                      i = getI(...)
                      circos.genomicLines(region, value, col="blue",lwd=0.1,"type = 'l'")
                    })

bed2=readRDS(file="E:/PHD/Projects/AA_Circos/INDELs_counts.rds")
circos.genomicTrack(bed2, track.height = h, bg.border = FALSE,
                    panel.fun = function(region, value,...) {
                      i = getI(...)
                      circos.genomicLines(region, value, col="red",lwd=0.1,"type = 'l'")
                    })

bed3=readRDS(file="E:/PHD/Projects/AA_Circos/SNP_counts_caseonly.rds")
circos.genomicTrack(bed3, track.height = h, bg.border = FALSE,
                    panel.fun = function(region, value,...) {
                      i = getI(...)
                      circos.genomicLines(region, value, col="blue",lwd=0.1,"type = 'l'")
                    })

bed4=readRDS(file="E:/PHD/Projects/AA_Circos/INDELs_counts_caseonly.rds")
circos.genomicTrack(bed4, track.height = h, bg.border = FALSE,
                    panel.fun = function(region, value,...) {
                      i = getI(...)
                      circos.genomicLines(region, value, col="red",lwd=0.1,"type = 'l'")
                    })



