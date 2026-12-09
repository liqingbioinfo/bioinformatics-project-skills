library(data.table)
# library(tidyverse)
library(dplyr)
library(tidyr)
library(stringr)
library(openxlsx)
library(readxl)

####### selecting significant snps (p<5e-08) from GWAS meta #########

setwd("/nobackup/sbcs/lyul1/IBD/metal_v2")

####### read in previous gwas significant snps #######
# EUR
kn_cd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/v1.0/cd_5e-8.txt")
colnames(kn_cd_sig)[9]<- "MarkerName"

kn_uc_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/v1.0/uc_5e-8.txt")
colnames(kn_uc_sig)[9]<- "MarkerName"

kn_ibd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/v1.0/ibd_5e-8.txt")
colnames(kn_ibd_sig)[9]<- "MarkerName"

kn_ibd_all_sig<- rbind(kn_cd_sig, kn_uc_sig, kn_ibd_sig)

# EAS ***** please note here, the reference previous snp list for EUREAS meta are based on 3EUR gwas and 1EAS only gwas
kn_eascd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/v1.0/EASEUR_cd_5e-8.txt")
colnames(kn_eascd_sig)[9]<- "MarkerName"

kn_easuc_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/v1.0/EASEUR_uc_5e-8.txt")
colnames(kn_easuc_sig)[9]<- "MarkerName"

kn_easibd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/v1.0/EASEUR_ibd_5e-8.txt")
colnames(kn_easibd_sig)[9]<- "MarkerName"

kn_easibd_all_sig<- rbind(kn_eascd_sig, kn_easuc_sig, kn_easibd_sig)


####### Meta Results #######
## EUR ## Allele 1 = EA; Allele 2 = NEA
# cd
cd<-  read.table("EUR_CD_META1.TBL",header=T, sep="\t", stringsAsFactors = F)
# uc
uc<-  read.table("EUR_UC_META1.TBL",header=T, sep="\t", stringsAsFactors = F)
# ibd
ibd<-  read.table("EUR_IBD_META1.TBL",header=T, sep="\t", stringsAsFactors = F)

## EASEUR ##
# cd
eascd<- read.table("./EASEUR.meta/EASEUR_CD_META1.TBL", header = T, sep = "\t", stringsAsFactors = F)
# uc
easuc<- read.table("./EASEUR.meta/EASEUR_UC_META1.TBL", header = T, sep = "\t", stringsAsFactors = F)
# ibd
easibd<- read.table("./EASEUR.meta/EASEUR_IBD_META1.TBL", header = T, sep = "\t", stringsAsFactors = F)



select_sig<- function(meta, known_snp, trait) {

  # select 1: significant snps (5e-08) in gwas meta
  
  meta_sig1<- filter(meta, meta$P.value<5e-08) 
  
  meta_sig1<- meta_sig1 %>% mutate(
    MarkerName_dup=MarkerName) %>% 
    separate(MarkerName_dup, into = c("CHR", "POS"), sep = ":") %>% 
    arrange(CHR, POS)
  
  # select 2: significant snps (5e-08) in gwas meta but not in previous gawss
  
  meta_sig2 <- anti_join(meta_sig1, known_snp, by = "MarkerName")
  
  return(list(sig1 = meta_sig1, sig2 = meta_sig2))
}

sig_cd<- select_sig(cd, kn_cd_sig, "EUR_CD_META")
sig_uc<- select_sig(uc, kn_uc_sig, "EUR_UC_META")
sig_ibd<- select_sig(ibd, kn_ibd_all_sig, "EUR_IBD_META")

sig_eascd<- select_sig(eascdo, kn_eascd_sig, "EASEUR_CD_META")
sig_easuc<- select_sig(easuc, kn_easuc_sig, "EASEUR_UC_META")
sig_easibd<- select_sig(easibd, kn_easibd_all_sig, "EASEUR_IBD_META")


# select 3: check whether meta.sign.snps are within 500kb of any SNP in gwas sig.snps
# window <- 500000
select_sig_500kb <- function(meta_sig, known_snp) {
  
  # check whether meta.sign.snps are within 500kb of any SNP in gwas sig.snps
  meta_sig$within_500kb <- apply(meta_sig, 1, function(row) {
    
    any(abs(known_snp$POS - as.numeric(row["POS"])) <= 500000 & known_snp$CHR == as.numeric(row["CHR"]))
  })
  
  # check whether meta.sign.snps are within 1000kb of any SNP in gwas sig.snps
  meta_sig$within_1mb <- apply(meta_sig, 1, function(row) {
    
    any(abs(known_snp$POS - as.numeric(row["POS"])) <= 1000000 & known_snp$CHR == as.numeric(row["CHR"]))
  })
  
  return(meta_sig)
}

sig_cd[["sig2"]] <- select_sig_500kb(sig_cd[["sig2"]], kn_cd_sig)

sig_uc[["sig2"]] <- select_sig_500kb(sig_uc[["sig2"]], kn_uc_sig)

sig_ibd[["sig2"]] <- select_sig_500kb(sig_ibd[["sig2"]], kn_ibd_all_sig)

sig_eascd[["sig2"]] <- select_sig_500kb(sig_eascd[["sig2"]], kn_eascd_sig)

sig_easuc[["sig2"]] <- select_sig_500kb(sig_easuc[["sig2"]], kn_easuc_sig)

sig_easibd[["sig2"]] <- select_sig_500kb(sig_easibd[["sig2"]], kn_easibd_all_sig)

# select 4: snps that are not within 500kb
select_novel<- function(sig)  {
  
  meta_sig_novel_500kb<-  filter(sig[["sig2"]], sig[["sig2"]]$within_500kb == FALSE)
  
  meta_sig_novel_1mb<-  filter(sig[["sig2"]], sig[["sig2"]]$within_1mb == FALSE)
  
  meta_sig_list <- append(sig, list(sig_novel_500kb= meta_sig_novel_500kb, sig_novel_1mb= meta_sig_novel_1mb))
}
  
sig_cd <- select_novel(sig_cd)

sig_uc <- select_novel(sig_uc)

sig_ibd <- select_novel(sig_ibd)

sig_eascd <- select_novel(sig_eascd)

sig_easuc <- select_novel(sig_easuc)

sig_easibd <- select_novel(sig_easibd)


# write results to an excel
wr_tables <- function(lists, traits) {
  wb <- createWorkbook()
  
  for (name in names(lists)) {
    addWorksheet(wb, sheetName = name)
    writeData(wb, sheet = name, x = lists[[name]])
  }
  
  saveWorkbook(wb, paste0("./select/", traits, "_5e-08.xlsx"), overwrite = TRUE)
}
wr_tables(sig_cd, "EUR_CD")
wr_tables(sig_uc, "EUR_UC")
wr_tables(sig_ibd, "EUR_IBD")

wr_tables(sig_eascd, "EASEUR_CD")
wr_tables(sig_easuc, "EASEUR_UC")
wr_tables(sig_easibd, "EASEUR_IBD")


