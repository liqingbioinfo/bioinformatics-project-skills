library(data.table)
# library(tidyverse)
library(dplyr)
library(tidyr)

########## converting grch37 build to grch38 for NG 17 paper ############

# format chr:pos for liftover ucsc online conversion
setwd("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG")
ibd_list=c("cd_build37_40266_20161107.txt","ibd_build37_59957_20161107.txt", "uc_build37_45975_20161107.txt")
ng17<- "/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG/processed/"
# cd

format_pos<- function(dt, trait) {
   cd <- dt %>%
   separate(MarkerName, into = c("chr_pos", "alleles"), sep = "_") %>%
     separate(chr_pos, into = c("chr", "pos"), sep = ":")
  cd<- cd[,-3]
  cd$chrpos <- paste0("chr", cd$chr, ":",
                       format(cd$pos, big.mark = ",", scientific = FALSE),
                       "-",
                       format(cd$pos, big.mark = ",", scientific = FALSE))

     write.table(cd, paste0(ng17, "chrpos_",trait, ".txt"), sep = "\t", row.names = FALSE, col.names = F, quote = FALSE)

   }

ng17_cd <-  fread(ibd_list[1], select = 1)
ng17_uc <-  fread(ibd_list[3], select = 1)
ng17_ibd <-  fread(ibd_list[2], select = 1)

format_pos(ng17_cd, "cd")
format_pos(ng17_uc, "uc")
format_pos(ng17_ibd, "ibd")

########## Liftover grch37->38 ############
### using liftover online tool to get the successful conversion and failed output file

# select the success conversion
select_success<- function(uc, df, success, trait) {
  uc <- uc %>%
    mutate(MarkerName_dupl = MarkerName) %>%
    separate(MarkerName_dupl, into = c("chr_pos", "alleles"), sep = "_")

  
  colnames(df)[1]<- "chr_pos"
  df <- df %>%
    separate(chr_pos, into = c("chr_pos", "null"), sep = "-") %>%
    select(chr_pos) %>%
    mutate(chr_pos = gsub("^chr", "", chr_pos))
  
  # value <- df1$chr_pos
  # index<- which(uc$chr_pos == value, arr.ind = TRUE)
  
  matching_index<- which(uc$chr_pos %in% df$chr_pos)
  uc_filtered <- uc[-matching_index, ] %>% as.data.frame()

  colnames(success)[1]<- "hg38chr_pos"
  combined<- cbind(uc_filtered, success) 
  
  combined <- combined %>%
    mutate(
      CHR = as.integer(sub("chr(.*):.*", "\\1", hg38chr_pos)),
      POS = as.integer(sub(".*:(.*)-.*", "\\1", hg38chr_pos))
    )
  
  combined <- combined %>%
    select(-hg38chr_pos)
  
  write.table(combined, paste0(ng17, trait,"_build38.txt"), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  
}

ng17_cd <-  fread(ibd_list[1])
failed_cd <- read.table("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG/processed/liftover/cd_failed.txt", header = FALSE, sep = "\t")
success_cd<- read.table("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG/processed/liftover/cd_success_hglft_genome_3910e_571cb0.bed", header = F, sep = "\t", stringsAsFactors = F) %>% as.data.frame() 

ng17_uc <-  fread(ibd_list[3])
failed_uc <- read.table("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG/processed/liftover/uc_failed.txt", header = FALSE, sep = "\t")
success_uc<- read.table("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG/processed/liftover/uc_success_hglft_genome_3cc68_574470.bed", header = F, sep = "\t", stringsAsFactors = F) %>% as.data.frame() 

ng17_ibd <- fread(ibd_list[2])
failed_ibd <- read.table("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG/processed/liftover/ibd_failed.txt", header = FALSE, sep = "\t")
success_ibd<- read.table("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_2017NG/processed/liftover/ibd_success_hglft_genome_2e90a_592350.bed", header = F, sep = "\t", stringsAsFactors = F) %>% as.data.frame() 

select_success(ng17_cd, failed_cd, success_cd, "cd")
select_success(ng17_uc, failed_uc, success_uc, "uc")
select_success(ng17_ibd, failed_ibd, success_ibd, "ibd")


