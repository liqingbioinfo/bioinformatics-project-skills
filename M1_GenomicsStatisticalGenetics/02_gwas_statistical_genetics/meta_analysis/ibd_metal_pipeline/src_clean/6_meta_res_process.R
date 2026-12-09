library(data.table)
# library(tidyverse)
library(dplyr)
library(tidyr)
library(stringr)
library(openxlsx)
library(readxl)


######## map rsids, alt, ref alleles, and maf to gwas meta significant snps ######
setwd("/nobackup/sbcs/lyul1/IBD/metal_v2")

####### read meta significant results #######
# eur
sig_cd <- read_excel("./select/EUR_CD_5e-08.xlsx", sheet = 1) %>% as.data.frame()
sig_uc <- read_excel("./select/EUR_UC_5e-08.xlsx", sheet = 1) %>% as.data.frame()
sig_ibd <- read_excel("./select/EUR_IBD_5e-08.xlsx", sheet = 1) %>% as.data.frame()
# eas eur
sig_eascd <- read_excel("./select/EASEUR_CD_5e-08.xlsx", sheet = 1) %>% as.data.frame()
sig_easuc <- read_excel("./select/EASEUR_UC_5e-08.xlsx", sheet = 1) %>% as.data.frame()
sig_easibd <- read_excel("./select/EASEUR_IBD_5e-08.xlsx", sheet = 1) %>% as.data.frame()


############ map rsid, ref, alt alleles, freq in EUR ref data ##############

# loop through chr 1 to 22
ref_process <- function(chr_id) {
  # read bim files
  path_bim <- sprintf("/nobackup/sbcs/chenz27/For_others/GuoLab/Reference/1KG_hg38/EUR/processed/chr%d.EUR.bim", chr_id)
  
  ref_bim <- fread(path_bim)
  
  header1<- c("CHR",	"SNP",	"GENO",	"BP",	"ALT",	"REF")
  colnames(ref_bim)<- header1
  ref_bim<-  ref_bim %>% select(, -c("GENO"))
  
  ref_bim <- ref_bim %>%
    rowwise() %>%
    mutate(Allele1_sorted = pmin(ALT, REF),
           Allele2_sorted = pmax(ALT, REF)) %>%
    ungroup()
  
  # markername (chr:pos:a1:a2)
  # ref_bim<- ref_bim %>% mutate(
  #   MarkerName = paste0(CHR, ":", BP, ":", A1_sorted, ":", A2_sorted))
  
  # frq file to get maf
  path_frq <- sprintf("/nobackup/sbcs/chenz27/For_others/GuoLab/Reference/1KG_hg38/EUR/processed/chr%d.EUR.frq", chr_id)
  
  ref_frq <- fread(path_frq)
  
  header2<- c("CHR","SNP","ALT","REF","MAF","NCHROBS")
  colnames(ref_frq)<- header2
  
  ref_frq<- ref_frq %>% select(, c("MAF","NCHROBS"))
  
  # merged_bim_frq<- merge(ref_bim, ref_frq, by = c("SNP","ALT","REF"), all.x = T, all.y = T, allow.cartesian = T)
  cb_bim_frq<- cbind(ref_bim, ref_frq)
  
  return(cb_bim_frq)
  
}


map_ref_to_gwas <- function(gwas, chr_id) {
  
  # read processed ref data for the given chr
  ref <- ref_process(chr_id)
  
  # filter GWAS data for the current chr
  gwas <- gwas %>%
    mutate(Allele1 = toupper(Allele1),
           Allele2 = toupper(Allele2))
  
  gwas <- gwas %>%
    rowwise() %>%
    mutate(Allele1_sorted = pmin(Allele1, Allele2),
           Allele2_sorted = pmax(Allele1, Allele2)) %>%
    ungroup()

  colnames(gwas)[9]<- "BP"
  
  gwas_chr <- gwas %>%
    filter(CHR == chr_id)
  
  # merge bim.frq with gwas meta results
  merged_data <- merge(gwas_chr, ref, by = c("CHR", "BP", "Allele1_sorted", "Allele2_sorted"), all.x = T)
  
  merged_data<- merged_data %>% select(, c("CHR", "BP", "ALT", "REF", "SNP", "MarkerName", "Allele1", 
                                           "Allele2", "Effect", "StdErr", "P.value", "Direction", "MAF", "NCHROBS"))
  
  return(merged_data)
  
}

res_process <- function(merged, trait) {
  
  # gwas <- read.table(merged, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  gwas<- merged
  
  # map by chr
  mapped <- lapply(1:22, function(chr_id) map_ref_to_gwas(gwas, chr_id)) %>%
    bind_rows() %>% 
    arrange(CHR, BP)
  
  write.csv(mapped, trait, row.names = F)
  
  # select 2: significant snps (5e-08) in gwas meta but not in previous gawss
  
  # meta_sig2 <- anti_join(mapped, known_snp, by = "MarkerName")
  
  return(mapped)

}


mapped_cd<- res_process(sig_cd, "./select/EUR_CD_5e-08.csv")
mapped_uc<- res_process(sig_uc, "./select/EUR_UC_5e-08.csv")
mapped_ibd<- res_process(sig_ibd, "./select/EUR_IBD_5e-08.csv")

mapped_eascd <- res_process(sig_eascd, "./select/EASEUR_CD_5e-08_eurfrq.csv")
mapped_easuc <- res_process(sig_easuc,  "./select/EASEUR_UC_5e-08_eurfrq.csv")
mapped_easibd <- res_process(sig_easibd, "./select/EASEUR_IBD_5e-08_eurfrq.csv")



############ map rsid, ref, alt alleles, freq in EAS ref data ##############

# loop through chr 1 to 22
ref_process <- function(chr_id) {
  # read bim files
  path_bim <- sprintf("/nobackup/sbcs/chenz27/For_others/GuoLab/Reference/1KG_hg38/EAS/processed/chr%d.EAS.bim", chr_id)
  
  ref_bim <- fread(path_bim)
  
  header1<- c("CHR",	"SNP",	"GENO",	"BP",	"ALT",	"REF")
  colnames(ref_bim)<- header1
  ref_bim<-  ref_bim %>% select(, -c("GENO"))
  
  ref_bim <- ref_bim %>%
    rowwise() %>%
    mutate(Allele1_sorted = pmin(ALT, REF),
           Allele2_sorted = pmax(ALT, REF)) %>%
    ungroup()
  
  # markername (chr:pos:a1:a2)
  # ref_bim<- ref_bim %>% mutate(
  #   MarkerName = paste0(CHR, ":", BP, ":", A1_sorted, ":", A2_sorted))
  
  # frq file to get maf
  path_frq <- sprintf("/nobackup/sbcs/chenz27/For_others/GuoLab/Reference/1KG_hg38/EAS/processed/chr%d.EAS.frq", chr_id)
  
  ref_frq <- fread(path_frq)
  
  header2<- c("CHR","SNP","ALT","REF","MAF","NCHROBS")
  colnames(ref_frq)<- header2
  
  ref_frq<- ref_frq %>% select(, c("MAF","NCHROBS"))
  
  # merged_bim_frq<- merge(ref_bim, ref_frq, by = c("SNP","ALT","REF"), all.x = T, all.y = T, allow.cartesian = T)
  cb_bim_frq<- cbind(ref_bim, ref_frq)
  
  return(cb_bim_frq)
  
}


map_ref_to_gwas <- function(gwas, chr_id) {
  
  # read processed ref data for the given chr
  ref <- ref_process(chr_id)
  
  # filter GWAS data for the current chr
  gwas <- gwas %>%
    mutate(Allele1 = toupper(Allele1),
           Allele2 = toupper(Allele2))
  
  gwas <- gwas %>%
    rowwise() %>%
    mutate(Allele1_sorted = pmin(Allele1, Allele2),
           Allele2_sorted = pmax(Allele1, Allele2)) %>%
    ungroup()
  
  colnames(gwas)[9]<- "BP"
  
  gwas_chr <- gwas %>%
    filter(CHR == chr_id)
  
  # merge bim.frq with gwas meta results
  merged_data <- merge(gwas_chr, ref, by = c("CHR", "BP", "Allele1_sorted", "Allele2_sorted"), all.x = T)
  
  merged_data<- merged_data %>% select(, c("CHR", "BP", "ALT", "REF", "SNP", "MarkerName", "Allele1", 
                                           "Allele2", "Effect", "StdErr", "P.value", "Direction", "MAF", "NCHROBS"))
  
  return(merged_data)
  
}

res_process <- function(merged, trait) {
  
  # gwas <- read.table(merged, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  gwas<- merged
  
  # map by chr
  mapped <- lapply(1:22, function(chr_id) map_ref_to_gwas(gwas, chr_id)) %>%
    bind_rows() %>% 
    arrange(CHR, BP)
  
  write.csv(mapped, trait, row.names = F)
  
  # select 2: significant snps (5e-08) in gwas meta but not in previous gawss
  
  # meta_sig2 <- anti_join(mapped, known_snp, by = "MarkerName")
  
  return(mapped)
  
}

mapped_eascd <- res_process(sig_eascd, "./select/EASEUR_CD_5e-08_easfrq.csv")
mapped_easuc <- res_process(sig_easuc,  "./select/EASEUR_UC_5e-08_easfrq.csv")
mapped_easibd <- res_process(sig_easibd, "./select/EASEUR_IBD_5e-08_easfrq.csv")