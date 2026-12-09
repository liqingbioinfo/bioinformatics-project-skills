library(circlize)
library(data.table)
set.seed(2023-03-28)
ymin=-log10(0.05)
p_cut=1e-5
h=0.15
#===================Prepare Data=====================
gwas_data_snps_raw=fread("E:/PHD/Projects/AA_Circos/AABCGwsu_P_AABCG_P_SNPs_maf0.01.csv",sep=",")
gwas_data_indels_raw=fread("E:/PHD/Projects/AA_Circos/AABCGwsu_P_AABCG_P_INDELs_maf0.01.csv",sep=",")

SNP track 1 
gwas_data_snps=gwas_data_snps_raw[gwas_data_snps_raw$nlogAABCGwsu_P>ymin,]
gwas_data_snps_phigh = gwas_data_snps[gwas_data_snps$nlogAABCGwsu_P<=-log10(p_cut)]
srow=nrow(gwas_data_snps_phigh)
bed1=gwas_data_snps_phigh[1:srow, 1:2]
bed1=cbind(bed1,gwas_data_snps_phigh$BP)
bed1=cbind(bed1,gwas_data_snps_phigh$nlogAABCGwsu_P)
colnames(bed1) <- c("CHR","START","END","NlogAABCGwsu_P")

gwas_data_snps_plow = gwas_data_snps[gwas_data_snps$nlogAABCGwsu_P>-log10(p_cut)]
srow=nrow(gwas_data_snps_plow)
bed2=gwas_data_snps_plow[1:srow, 1:2]
bed2=cbind(bed2,gwas_data_snps_plow$BP)
bed2=cbind(bed2,gwas_data_snps_plow$nlogAABCGwsu_P)
colnames(bed2) <- c("CHR","START","END","NlogAABCGwsu_P")

bed_list =list(bed1,bed2)
saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs.rds")

SNP track 2
gwas_data_indels=gwas_data_indels_raw[gwas_data_indels_raw$nlogAABCGwsu_P>ymin,]
gwas_data_indels_phigh = gwas_data_indels[gwas_data_indels$nlogAABCGwsu_P<=-log10(p_cut)]
srow=nrow(gwas_data_indels_phigh)
bed1=gwas_data_indels_phigh[1:srow, 1:2]
bed1=cbind(bed1,gwas_data_indels_phigh$BP)
bed1=cbind(bed1,gwas_data_indels_phigh$nlogAABCGwsu_P)
colnames(bed1) <- c("CHR","START","END","NlogAABCGwsu_P")

gwas_data_indels_plow = gwas_data_indels[gwas_data_indels$nlogAABCGwsu_P>-log10(p_cut)]
srow=nrow(gwas_data_indels_plow)
bed2=gwas_data_indels_plow[1:srow, 1:2]
bed2=cbind(bed2,gwas_data_indels_plow$BP)
bed2=cbind(bed2,gwas_data_indels_plow$nlogAABCGwsu_P)
colnames(bed2) <- c("CHR","START","END","NlogAABCGwsu_P")

bed_list =list(bed1,bed2)
saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_INDELs.rds")

SNP track 3
gwas_data_snps=gwas_data_snps_raw[gwas_data_snps_raw$nlogAABCG_P>ymin,]
gwas_data_snps_phigh = gwas_data_snps[gwas_data_snps$nlogAABCG_P<=-log10(p_cut)]
srow=nrow(gwas_data_snps_phigh)
bed1=gwas_data_snps_phigh[1:srow, 1:2]
bed1=cbind(bed1,gwas_data_snps_phigh$BP)
bed1=cbind(bed1,gwas_data_snps_phigh$nlogAABCG_P)
colnames(bed1) <- c("CHR","START","END","NlogAABCG_P")

gwas_data_snps_plow = gwas_data_snps[gwas_data_snps$nlogAABCG_P>-log10(p_cut)]
srow=nrow(gwas_data_snps_plow)
bed2=gwas_data_snps_plow[1:srow, 1:2]
bed2=cbind(bed2,gwas_data_snps_plow$BP)
bed2=cbind(bed2,gwas_data_snps_plow$nlogAABCG_P)
colnames(bed2) <- c("CHR","START","END","NlogAABCG_P")

bed_list =list(bed1,bed2)
saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs.rds")

SNP track 4
gwas_data_indels=gwas_data_indels_raw[gwas_data_indels_raw$nlogAABCG_P>ymin,]
gwas_data_indels_phigh = gwas_data_indels[gwas_data_indels$nlogAABCG_P<=-log10(p_cut)]
srow=nrow(gwas_data_indels_phigh)
bed1=gwas_data_indels_phigh[1:srow, 1:2]
bed1=cbind(bed1,gwas_data_indels_phigh$BP)
bed1=cbind(bed1,gwas_data_indels_phigh$nlogAABCG_P)
colnames(bed1) <- c("CHR","START","END","NlogAABCG_P")

gwas_data_indels_plow = gwas_data_indels[gwas_data_indels$nlogAABCG_P>-log10(p_cut)]
srow=nrow(gwas_data_indels_plow)
bed2=gwas_data_indels_plow[1:srow, 1:2]
bed2=cbind(bed2,gwas_data_indels_plow$BP)
bed2=cbind(bed2,gwas_data_indels_plow$nlogAABCG_P)
colnames(bed2) <- c("CHR","START","END","NlogAABCG_P")

bed_list =list(bed1,bed2)
saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCG_P_INDELs.rds")

#===============================Draw Circos================================
circos.clear()
circos.par("start.degree" = 90, 
           "track.height" = 0.15,
           "gap.degree" = rep(c(2), 23))
circos.initializeWithIdeogram(chromosome.index = paste0("chr", c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,"X")),species = "hg38")

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs.rds")
#colors = c("#C5E1EF", "#045275")
colors = c("#045275", "#045275")
circos.genomicTrack(bed_list, track.height = h, bg.border = FALSE, panel.fun = function(region, value,...) {
  i = getI(...)
  circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_INDELs.rds")
#colors = c("#F2ACCA", "#E31A1C")
colors = c("#E31A1C", "#E31A1C")
circos.genomicTrack(bed_list, track.height = h, bg.border = FALSE, panel.fun = function(region, value,...) {
  i = getI(...)
  circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})


bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs.rds")
#colors = c("#C5E1EF", "#045275")
colors = c("#045275", "#045275")
circos.genomicTrack(bed_list, track.height = h, bg.border = FALSE, panel.fun = function(region, value,...) {
  i = getI(...)
  circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCG_P_INDELs.rds")
#colors = c("#F2ACCA", "#E31A1C")
colors = c("#E31A1C", "#E31A1C")
circos.genomicTrack(bed_list, track.height = h, bg.border = FALSE, panel.fun = function(region, value,...) {
  i = getI(...)
  circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})
#================================================================

