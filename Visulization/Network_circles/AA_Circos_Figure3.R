library(circlize)
library(data.table)
set.seed(2023-03-28)
ymin=0
p_cut=0.05
#===================Prepare Data=====================
# gwas_data_syno_raw=fread("E:/PHD/Projects/AA_Circos/AABCGwsu_P_AABCG_P_maf0.01_synon.csv",sep=",")
# # SNP track 1 
# gwas_data_syno=gwas_data_syno_raw[gwas_data_syno_raw$nlogAABCGwsu_P>ymin,]
# 
# gwas_data_syno_phigh = gwas_data_syno[gwas_data_syno$nlogAABCGwsu_P<=-log10(p_cut)]
# srow=nrow(gwas_data_syno_phigh)
# bed1=gwas_data_syno_phigh[1:srow, 2:3]
# bed1=cbind(bed1,gwas_data_syno_phigh$BP)
# bed1=cbind(bed1,gwas_data_syno_phigh$nlogAABCGwsu_P)
# colnames(bed1) <- c("CHR","START","END","NlogAABCGwsu_P")
# 
# gwas_data_syno_plow = gwas_data_syno[gwas_data_syno$nlogAABCGwsu_P>-log10(p_cut)]
# srow=nrow(gwas_data_syno_plow)
# bed2=gwas_data_syno_plow[1:srow, 2:3]
# bed2=cbind(bed2,gwas_data_syno_plow$BP)
# bed2=cbind(bed2,gwas_data_syno_plow$nlogAABCGwsu_P)
# colnames(bed2) <- c("CHR","START","END","NlogAABCGwsu_P")
# bed_list=list(bed1,bed2)
# saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs_synon.rds")
# 
# # SNP track 2
# gwas_data_syno=gwas_data_syno_raw[gwas_data_syno_raw$nlogAABCG_P>ymin,]
# 
# gwas_data_syno_phigh = gwas_data_syno[gwas_data_syno$nlogAABCG_P<=-log10(p_cut)]
# srow=nrow(gwas_data_syno_phigh)
# bed1=gwas_data_syno_phigh[1:srow, 2:3]
# bed1=cbind(bed1,gwas_data_syno_phigh$BP)
# bed1=cbind(bed1,gwas_data_syno_phigh$nlogAABCG_P)
# colnames(bed1) <- c("CHR","START","END","NlogAABCG_P")
# 
# gwas_data_syno_plow = gwas_data_syno[gwas_data_syno$nlogAABCG_P>-log10(p_cut)]
# srow=nrow(gwas_data_syno_plow)
# bed2=gwas_data_syno_plow[1:srow, 2:3]
# bed2=cbind(bed2,gwas_data_syno_plow$BP)
# bed2=cbind(bed2,gwas_data_syno_plow$nlogAABCG_P)
# colnames(bed2) <- c("CHR","START","END","NlogAABCG_P")
# 
# bed_list=list(bed1,bed2)
# saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs_synon.rds")
# 
# #================================================================
# gwas_data_mis_raw=fread("E:/PHD/Projects/AA_Circos/AABCGwsu_P_AABCG_P_maf0.01_missense.csv",sep=",")
# 
# # SNP track 3
# gwas_data_mis=gwas_data_mis_raw[gwas_data_mis_raw$nlogAABCGwsu_P>ymin,]
# 
# gwas_data_mis_phigh = gwas_data_mis[gwas_data_mis$nlogAABCGwsu_P<=-log10(p_cut)]
# srow=nrow(gwas_data_mis_phigh)
# bed1=gwas_data_mis_phigh[1:srow, 2:3]
# bed1=cbind(bed1,gwas_data_mis_phigh$BP)
# bed1=cbind(bed1,gwas_data_mis_phigh$nlogAABCGwsu_P)
# colnames(bed1) <- c("CHR","START","END","NlogAABCGwsu_P")
# 
# gwas_data_mis_plow = gwas_data_mis[gwas_data_mis$nlogAABCGwsu_P>-log10(p_cut)]
# srow=nrow(gwas_data_mis_plow)
# bed2=gwas_data_mis_plow[1:srow, 2:3]
# bed2=cbind(bed2,gwas_data_mis_plow$BP)
# bed2=cbind(bed2,gwas_data_mis_plow$nlogAABCGwsu_P)
# colnames(bed2) <- c("CHR","START","END","NlogAABCGwsu_P")
# 
# bed_list=list(bed1,bed2)
# saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs_mis.rds")
# 
# # SNP track 4
# gwas_data_mis_phigh = gwas_data_mis[gwas_data_mis$nlogAABCG_P<=-log10(p_cut)]
# srow=nrow(gwas_data_mis_phigh)
# bed1=gwas_data_mis_phigh[1:srow, 2:3]
# bed1=cbind(bed1,gwas_data_mis_phigh$BP)
# bed1=cbind(bed1,gwas_data_mis_phigh$nlogAABCG_P)
# colnames(bed1) <- c("CHR","START","END","NlogAABCG_P")
# 
# gwas_data_mis_plow = gwas_data_mis[gwas_data_mis$nlogAABCG_P>-log10(p_cut)]
# srow=nrow(gwas_data_mis_plow)
# bed2=gwas_data_mis_plow[1:srow, 2:3]
# bed2=cbind(bed2,gwas_data_mis_plow$BP)
# bed2=cbind(bed2,gwas_data_mis_plow$nlogAABCG_P)
# colnames(bed2) <- c("CHR","START","END","NlogAABCG_P")
# 
# bed_list=list(bed1,bed2)
# saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs_mis.rds")
# 
# 
# #================================================================
# gwas_data_dis_raw=fread("E:/PHD/Projects/AA_Circos/AABCGwsu_P_AABCG_P_maf0.01_disruptive.csv",sep=",")
# 
# # SNP track 5
# gwas_data_dis=gwas_data_dis_raw[gwas_data_dis_raw$nlogAABCGwsu_P>ymin,]
# 
# gwas_data_dis_phigh = gwas_data_dis[gwas_data_dis$nlogAABCGwsu_P<=-log10(0.05)]
# srow=nrow(gwas_data_dis_phigh)
# bed1=gwas_data_dis_phigh[1:srow, 2:3]
# bed1=cbind(bed1,gwas_data_dis_phigh$BP)
# bed1=cbind(bed1,gwas_data_dis_phigh$nlogAABCGwsu_P)
# colnames(bed1) <- c("CHR","START","END","NlogAABCGwsu_P")
# 
# gwas_data_dis_plow = gwas_data_dis[gwas_data_dis$nlogAABCGwsu_P>-log10(0.05)]
# srow=nrow(gwas_data_dis_plow)
# bed2=gwas_data_dis_plow[1:srow, 2:3]
# bed2=cbind(bed2,gwas_data_dis_plow$BP)
# bed2=cbind(bed2,gwas_data_dis_plow$nlogAABCGwsu_P)
# colnames(bed2) <- c("CHR","START","END","NlogAABCGwsu_P")
# 
# bed_list=list(bed1,bed2)
# saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs_dis.rds")
# 
# 
# # SNP track 6
# gwas_data_dis=gwas_data_dis_raw[gwas_data_dis_raw$nlogAABCG_P>ymin,]
# 
# gwas_data_dis_phigh = gwas_data_dis[gwas_data_dis$nlogAABCG_P<=-log10(0.05)]
# srow=nrow(gwas_data_dis_phigh)
# bed1=gwas_data_dis_phigh[1:srow, 2:3]
# bed1=cbind(bed1,gwas_data_dis_phigh$BP)
# bed1=cbind(bed1,gwas_data_dis_phigh$nlogAABCG_P)
# colnames(bed1) <- c("CHR","START","END","NlogAABCG_P")
# 
# gwas_data_dis_plow = gwas_data_dis[gwas_data_dis$nlogAABCG_P>-log10(0.05)]
# srow=nrow(gwas_data_dis_plow)
# bed2=gwas_data_dis_plow[1:srow, 2:3]
# bed2=cbind(bed2,gwas_data_dis_plow$BP)
# bed2=cbind(bed2,gwas_data_dis_plow$nlogAABCG_P)
# colnames(bed2) <- c("CHR","START","END","NlogAABCG_P")
# bed_list=list(bed1,bed2)
# saveRDS(bed_list, file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs_dis.rds")
# 

#============Plot Circos====================
circos.clear()
circos.par("start.degree" = 90, 
           "gap.degree" = rep(c(2), 23))
circos.initializeWithIdeogram(chromosome.index = paste0("chr", c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,"X")),species = "hg38")

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs_synon.rds")
colors = c("grey", "#009392")

circos.genomicTrack(bed_list, track.height =0.1, bg.border = FALSE, panel.fun = function(region, value,...) {
  i = getI(...)
	circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs_synon.rds")
colors = c("grey", "#39B185")
circos.genomicTrack(bed_list, track.height =0.1, bg.border = FALSE, panel.fun = function(region, value,...) {
	i = getI(...)
	circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs_mis.rds")
colors = c("grey", "#FD8D3C")
circos.genomicTrack(bed_list, track.height =0.1, bg.border = FALSE, panel.fun = function(region, value,...) {
	i = getI(...)
	circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs_mis.rds")
colors = c("grey", "#EEB479")
circos.genomicTrack(bed_list, track.height =0.1, bg.border = FALSE, panel.fun = function(region, value,...) {
	i = getI(...)
	circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})
  
bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCGwsu_P_SNPs_dis.rds")
colors = c("grey", "#7C1D6F")
circos.genomicTrack(bed_list, track.height =0.1, bg.border = FALSE, panel.fun = function(region, value,...) {
	i = getI(...)
	circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})

bed_list=readRDS(file = "E:/PHD/Projects/AA_Circos/AABCG_P_SNPs_dis.rds")
colors = c("grey", "#CF597E")
circos.genomicTrack(bed_list, track.height =0.1, bg.border = FALSE, panel.fun = function(region, value,...) {
	i = getI(...)
	circos.genomicPoints(region, value, pch = 16, cex = 0.5,col=colors[i])})