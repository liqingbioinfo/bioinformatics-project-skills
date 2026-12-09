library(data.table)
library(dplyr)
library(tidyr)


###### map rsid, ref, alt, allele freq for IBD known SNPs using 1KG Ref data, the purpose is to retain this information for ld clumping ########

# loop through chr 1 to 22
ref_process_eas <- function(chr_id) {
  
  # read bim files
  path_bim <- sprintf("/nobackup/sbcs/chenz27/For_others/GuoLab/Reference/1KG_hg38/EUR/processed/chr%d.EUR.bim", chr_id)
  
  ref_bim <- fread(path_bim)
  
  header1<- c("CHR",	"SNP",	"GENO",	"BP",	"ALT",	"REF")
  colnames(ref_bim)<- header1
  ref_bim<-  ref_bim %>% select(, -c("GENO"))
  ref_bim$CHR<- as.integer(ref_bim$CHR)
  ref_bim$BP<- as.integer(ref_bim$BP)  
  
  ref_bim <- ref_bim %>%
    rowwise() %>%
    mutate(Allele1_sorted = pmin(ALT, REF),
           Allele2_sorted = pmax(ALT, REF)) %>%
    ungroup()
  
  return(ref_bim)
  
}

map_ref_to_gwas_eas <- function(gwas, chr_id) {
  
  # read processed ref data for current chr
  ref <- ref_process_eas(chr_id)
  
  # filter SNPs for current chr
  colnames(gwas)[3]<- "BP"
  gwas$CHR<- as.integer(gwas$CHR)
  gwas$BP<- as.integer(gwas$BP)  
  gwas_chr <- gwas %>%
    filter(CHR == chr_id)
  
  gwas_chr$REF <- toupper(gwas_chr$REF)   
  gwas_chr$EA <- toupper(gwas_chr$EA) 
  
  gwas_chr <- gwas_chr %>%
    rowwise() %>%
    mutate(Allele1_sorted = pmin(REF, EA),
           Allele2_sorted = pmax(REF, EA)) %>%
    ungroup()
  
  # merge bim.frq with gwas significant snps
  merged_data <- merge(gwas_chr, ref, by = c("CHR", "BP", "Allele1_sorted", "Allele2_sorted"), all.x = T)
  
  merged_data<- merged_data %>% select(, -c("Allele1_sorted", "Allele2_sorted"))
  
  return(merged_data)
  
}

res_process_eas <- function(merged, trait) {
  
  gwas<- merged
  
  # map by chr
  mapped <- lapply(1:22, function(chr_id) map_ref_to_gwas_eas(gwas, chr_id)) %>%
    bind_rows() %>% 
    arrange(CHR, BP)
  
  write.table(mapped, paste0(eas, trait, "_markername_SNP.txt"), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  
  return(mapped)
}


eas<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/"

cd<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/cd_5e-8.txt", fill = T) 
res_process_eas(cd, "cd_5e-8")

easeur_cd <- fread(paste0(eas,"EASEUR_cd_5e-8.txt"), fill = T)
res_process_eas(easeur_cd, "EASEUR_cd_5e-8")

uc<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/uc_5e-8.txt", fill = T) 
res_process_eas(uc, "uc_5e-8")

easeur_uc <- fread(paste0(eas,"EASEUR_uc_5e-8.txt"), fill = T)
res_process_eas(easeur_uc, "EASEUR_uc_5e-8")

ibd<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/ibd_all_5e-8.txt", fill = T)
res_process_eas(ibd, "ibd_5e-8")

ibd<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/ibd_all_5e-8.txt", fill = T)
res_process_eas(ibd, "ibd_all_5e-8")

easeur_ibd <- fread(paste0(eas,"EASEUR_ibd_5e-8.txt"), fill = T)
res_process_eas(easeur_ibd, "EASEUR_ibd_5e-8")

easeur_ibd<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_ibd_all_5e-8.txt", fill = T)
res_process_eas(easeur_ibd, "EASEUR_ibd_all_5e-8")




##### format data for clumping ######
cd<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/cd_5e-8_markername_SNP.txt" %>% fread()
uc<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/uc_5e-8_markername_SNP.txt" %>% fread()
ibd<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/ibd_5e-8_markername_SNP.txt" %>% fread()

eascd<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_cd_5e-8_markername_SNP.txt" %>% fread()
easuc<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_uc_5e-8_markername_SNP.txt" %>% fread()
easibd<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_ibd_5e-8_markername_SNP.txt" %>% fread()
kn_ibd_all_sig<- rbind(cd, uc, ibd)
#write.table(kn_ibd_all_sig, "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/ibd_all_5e-8_markername_SNP.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

kn_easibd_all_sig<- rbind(eascd, easuc, easibd)
#write.table(kn_easibd_all_sig, "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_ibd_all_5e-8_markername_SNP.txt", sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

# format data for PLINK clumping
formatpl<- function(data, trait) {
  
  data <- data %>%
    mutate(SNP = ifelse(is.na(SNP.y) | SNP.y == ".", SNP.x, SNP.y))
  
  data <- data[, c("SNP", "CHR", "BP", "EA", "REF.y", "pval")]
  
  colnames(data) <- c("SNP", "CHR", "BP", "A1", "A2", "P")
  
  write.table(data, paste0("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/clumping/input/",trait, "_5e-8.txt"), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  
}

formatpl(cd,"EUR_cd")
formatpl(uc,"EUR_uc")
formatpl(ibd,"EUR_ibd")
formatpl(kn_ibd_all_sig,"EUR_ibd_all")

formatpl(eascd,"EASEUR_cd")
formatpl(easuc,"EASEUR_uc")
formatpl(easibd,"EASEUR_ibd")
formatpl(kn_easibd_all_sig,"EASEUR_ibd_all")

# no duplicates version
formatpl<- function(data, trait) {
  
  data <- data %>%
    arrange(markernames, pval) %>%
    group_by(markernames) %>%
    slice(1) %>%
    ungroup()
  
  data <- data %>%
    mutate(SNP = ifelse(is.na(SNP.y) | SNP.y == ".", SNP.x, SNP.y))
  
  data <- data[, c("SNP", "CHR", "BP", "EA", "REF.y", "pval")]
  
  colnames(data) <- c("SNP", "CHR", "BP", "A1", "A2", "P")
  
  write.table(data, paste0("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/clumping/input/",trait, "5e-8_rmdup.txt"), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  
}


