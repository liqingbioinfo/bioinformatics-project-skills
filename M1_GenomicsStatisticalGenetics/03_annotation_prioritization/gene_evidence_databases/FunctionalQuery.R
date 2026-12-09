#conda activate twasguo
library("stringr")
library("data.table")
library("dplyr")
library("readxl")

wk="/work/long_lab/qli/postdoc/MethExpr/Manuscript_Tables_Figures/"

wk="/work/long_lab/qli/Enformer_DTL/Manuscript_Figures_Tables/"
genes=unique(as.vector(read_excel(paste0(wk,"supplementary_tables_20240720.xlsx"), sheet="S7", skip = 1)$Gene_name))

genes=unique(as.vector(fread("tmp.csv")$Gene_name))

#get_depmap_diseases()
#"Colorectal Adenocarcinoma", 
# [8] "Invasive Breast Carcinoma" 78 , [45] "Breast Neoplasm, NOS" 4, [71] "Breast Ductal Carcinoma In Situ", 
# [29] "Prostate Adenocarcinoma" 10 , [39] "Prostate Small Cell Carcinoma" 1 , [86] "Prostate Neuroendocrine Carcinoma" 1                                                                    
source("/nobackup/sbcs/liq17/ref/GeneFunctioalSupports/FunctionalBasic.R")

dep_scores = get_depmap_ceres_scores(genes,"Colorectal Adenocarcinoma")  #"Colorectal Adenocarcinoma", "Prostate Adenocarcinoma"
fwrite(dep_scores,"dep_scores.csv")

genes=unique(as.vector(read.csv("/nobackup/sbcs/liq17/CRC_proteins_2025/ms_tables_figures/HighConfidenceGenes.csv")$genename))
