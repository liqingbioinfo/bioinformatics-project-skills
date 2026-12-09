library(data.table)
# library(tidyverse)
library(dplyr)
library(tidyr)
library(stringr)
library(openxlsx)
library(readxl)

##### applying additional filters (eg., distance, MAF) and selecting loci; format data for clumping; selecting lead variants from clumped results #####

setwd("/nobackup/sbcs/lyul1/IBD/metal_v2/select")

####### read in previous gwas significant snps #######  ***** please note here, the reference previous snp list for EUREAS meta are based on 3EUR gwas, 1EAS only gwas, and 1EASEUR gwas meta.
kn_cd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/cd_5e-8_nodup.txt")
kn_uc_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/uc_5e-8_nodup.txt")

kn_ibd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/ibd_5e-8_nodup.txt")
kn_ibd_all_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/kn_ibd_all_sig_5e-8_nodup.txt")


kn_eascd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_cd_5e-8_nodup.txt")
kn_easuc_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_uc_5e-8_nodup.txt")

kn_easibd_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/EASEUR_ibd_5e-8_nodup.txt")
kn_easibd_all_sig<- fread("/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/kn_easibd_all_sig_5e-8_nodup.txt")

####### read processed meta results #######
## EUR ## Allele 1 = EA; Allele 2 = NEA
# cd
cd<-  read.csv("EUR_CD_5e-08.csv",header=T)
# uc
uc<-  read.csv("EUR_UC_5e-08.csv",header=T)
# ibd
ibd<-  read.csv("EUR_IBD_5e-08.csv",header=T) # bc original data has chr 23, while ref data dont have chr, so the number of snp in csv file is smaller.
ibd1 <- ibd %>% distinct(MarkerName, .keep_all = TRUE)

## EASEUR ## merge eas & eur minor allele frequency
# cd
eufrq_cd<- read.csv("EASEUR_CD_5e-08_eurfrq.csv", header = T)
eafrq_cd<- read.csv("EASEUR_CD_5e-08_easfrq.csv", header = T)
colnames(eafrq_cd)[13]<-"MAF.EAS"
colnames(eafrq_cd)[14]<-"NCHROBS.EAS"
eascd<- merge(eufrq_cd, eafrq_cd[, c(6,13,14)], by = "MarkerName")

# uc
eufrq_uc<- read.csv("EASEUR_UC_5e-08_eurfrq.csv", header = T)
eafrq_uc<- read.csv("EASEUR_UC_5e-08_easfrq.csv", header = T)
colnames(eafrq_uc)[13]<-"MAF.EAS"
colnames(eafrq_uc)[14]<-"NCHROBS.EAS"
easuc<- merge(eufrq_uc, eafrq_uc[, c(6,13,14)], by = "MarkerName")

# ibd
eufrq_ibd<- read.csv("EASEUR_IBD_5e-08_eurfrq.csv", header = T)
eafrq_ibd<- read.csv("EASEUR_IBD_5e-08_easfrq.csv", header = T)
colnames(eafrq_ibd)[13]<-"MAF.EAS"
colnames(eafrq_ibd)[14]<-"NCHROBS.EAS"
easibd<- merge(eufrq_ibd, eafrq_ibd[, c(6,13,14)], by = "MarkerName")


select_sig<- function(meta, known_snp) {
  
  # select 1: significant snps (5e-08) in gwas meta (have been done - res in cd/uc/ibd)
  
  # select 2: significant snps (5e-08) in gwas meta but not in previous gawss
  meta_sig1<- meta
  
  meta_sig2 <- anti_join(meta_sig1, known_snp, by = "MarkerName")
  
  return(list(sig1 = meta_sig1, sig2 = meta_sig2))
}

sig_cd<- select_sig(cd, kn_cd_sig)
sig_uc<- select_sig(uc, kn_uc_sig)
sig_ibd<- select_sig(ibd1, kn_ibd_all_sig)

sig_eascd<- select_sig(eascd, kn_eascd_sig)
sig_easuc<- select_sig(easuc, kn_easuc_sig)
sig_easibd<- select_sig(easibd, kn_easibd_all_sig)


# select 3: check whether meta.sign.snps are within 500kb of any SNP in gwas sig.snps
window <- 500000
select_sig_500kb <- function(meta_sig, known_snp) {
  
  # check whether meta.sign.snps are within 500kb of any SNP in gwas sig.snps
  meta_sig$within_500kb <- apply(meta_sig, 1, function(row) {
    
    any(abs(known_snp$POS - as.numeric(row["BP"])) <= 500000 & known_snp$CHR == as.numeric(row["CHR"]))
  })
  
  
  # check whether meta.sign.snps are within 1000kb of any SNP in gwas sig.snps
  meta_sig$within_1mb <- apply(meta_sig, 1, function(row) {
    
    any(abs(known_snp$POS - as.numeric(row["BP"])) <= 1000000 & known_snp$CHR == as.numeric(row["CHR"]))
  })
  
  # obtained common and rare variants based on MAF(EUR) and MAF.EAS
  if ("MAF" %in% colnames(meta_sig)) {
    meta_sig$common <- ifelse(meta_sig$MAF > 0.01, "common", "rare")
  }
  
  if ("MAF.EAS" %in% colnames(meta_sig)) {
    meta_sig$common <- ifelse(meta_sig$MAF > 0.01, "common", "rare")
    meta_sig$common.EAS <- ifelse(meta_sig$MAF.EAS > 0.01, "common", "rare")
    meta_sig$common.EUREAS <- ifelse(meta_sig$MAF.EAS > 0.01 & meta_sig$MAF > 0.01, "common", "rare")
  }
  
  return(meta_sig)
}

sig_cd[["sig2"]] <- select_sig_500kb(sig_cd[["sig2"]], kn_cd_sig)

sig_uc[["sig2"]] <- select_sig_500kb(sig_uc[["sig2"]], kn_uc_sig)

sig_ibd[["sig2"]] <- select_sig_500kb(sig_ibd[["sig2"]], kn_ibd_all_sig)

sig_eascd[["sig2"]] <- select_sig_500kb(sig_eascd[["sig2"]], kn_eascd_sig)

sig_easuc[["sig2"]] <- select_sig_500kb(sig_easuc[["sig2"]], kn_easuc_sig)

sig_easibd[["sig2"]] <- select_sig_500kb(sig_easibd[["sig2"]], kn_easibd_all_sig)

# select 4: snps that are not within 500kb  & select 5: common snp (maf>0.01)
select_novel<- function(sig)  {
  
  meta_sig_novel_500kb<-  filter(sig[["sig2"]], sig[["sig2"]]$within_500kb == FALSE)
  meta_sig_novel_500kb_common<-  filter(meta_sig_novel_500kb, meta_sig_novel_500kb$common == "common")
  meta_sig_novel_500kb_rare<-  filter(meta_sig_novel_500kb, meta_sig_novel_500kb$common == "rare")
  
  if  ("MAF.EAS" %in% colnames(meta_sig_novel_500kb)) {
    meta_sig_novel_500kb_common.EAS<-  filter(meta_sig_novel_500kb, meta_sig_novel_500kb$common.EAS == "common")
    meta_sig_novel_500kb_rare.EAS<-  filter(meta_sig_novel_500kb, meta_sig_novel_500kb$common.EAS == "rare")
    
    meta_sig_novel_500kb_common.EUREAS<-  filter(meta_sig_novel_500kb, meta_sig_novel_500kb$common.EUREAS == "common")
    meta_sig_novel_500kb_rare.EUREAS<-  filter(meta_sig_novel_500kb, meta_sig_novel_500kb$common.EUREAS == "rare")
    
  }
  
  meta_sig_novel_1mb<-  filter(sig[["sig2"]], sig[["sig2"]]$within_1mb == FALSE)
  meta_sig_novel_1mb_common<-  filter(meta_sig_novel_1mb, meta_sig_novel_1mb$common == "common")
  meta_sig_novel_1mb_rare<-  filter(meta_sig_novel_1mb, meta_sig_novel_1mb$common == "rare")
  
  if  ("MAF.EAS" %in% colnames(meta_sig_novel_1mb)) {
    meta_sig_novel_1mb_common.EAS<-  filter(meta_sig_novel_1mb, meta_sig_novel_1mb$common.EAS == "common")
    meta_sig_novel_1mb_rare.EAS<-  filter(meta_sig_novel_1mb, meta_sig_novel_1mb$common.EAS == "rare")
    
    meta_sig_novel_1mb_common.EUREAS<-  filter(meta_sig_novel_1mb, meta_sig_novel_1mb$common.EUREAS == "common")
    meta_sig_novel_1mb_rare.EUREAS<-  filter(meta_sig_novel_1mb, meta_sig_novel_1mb$common.EUREAS == "rare")
    
  }
  
  meta_sig_list <- append(sig, list(sig_novel_500kb= meta_sig_novel_500kb, sig_novel_500kb_common= meta_sig_novel_500kb_common,
                                    sig_novel_500kb_rare= meta_sig_novel_500kb_rare,
                                    sig_novel_1mb= meta_sig_novel_1mb, sig_novel_1mb_common= meta_sig_novel_1mb_common,
                                    sig_novel_1mb_rare= meta_sig_novel_1mb_rare))
  # append list if MAF.EAS exists
  if ("MAF.EAS" %in% colnames(meta_sig_novel_500kb)) {
    meta_sig_list <- append(meta_sig_list, list(sig_novel_500kb_common.EAS = meta_sig_novel_500kb_common.EAS,
                                                sig_novel_500kb_rare.EAS = meta_sig_novel_500kb_rare.EAS,
                                                sig_novel_500kb_common.EUREAS = meta_sig_novel_500kb_common.EUREAS,
                                                sig_novel_500kb_rare.EUREAS = meta_sig_novel_500kb_rare.EUREAS))
  }
  
  if ("MAF.EAS" %in% colnames(meta_sig_novel_1mb)) {
    meta_sig_list <- append(meta_sig_list, list(sig_novel_1mb_common.EAS = meta_sig_novel_1mb_common.EAS,
                                                sig_novel_1mb_rare.EAS = meta_sig_novel_1mb_rare.EAS,
                                                sig_novel_1mb_common.EUREAS = meta_sig_novel_1mb_common.EUREAS,
                                                sig_novel_1mb_rare.EUREAS = meta_sig_novel_1mb_rare.EUREAS))
  }
  
  return(meta_sig_list)
  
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
  
  saveWorkbook(wb, paste0(traits, "_5e-08_SNP.xlsx"), overwrite = TRUE)
}
wr_tables(sig_cd, "EUR_CD")
wr_tables(sig_uc, "EUR_UC")
wr_tables(sig_ibd, "EUR_IBD")

wr_tables(sig_eascd, "EASEUR_CD")
wr_tables(sig_easuc, "EASEUR_UC")
wr_tables(sig_easibd, "EASEUR_IBD")

#### format for clumping ####
dir<- "/nobackup/sbcs/lyul1/IBD/metal_v2/clumping/input/"
format_dt<- function(sig, trait) {
  col_select<- sig %>% select(, c("CHR","BP","Allele1","REF","SNP","P.value" ))
  colnames(col_select)[3]<- "A1"
  colnames(col_select)[4]<- "A2"
  colnames(col_select)[6]<- "P"
  
  write.table(col_select, paste0(dir, trait), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  
}

format_dt(sig_cd[["sig_novel_500kb"]], "EUR_CD_500k.txt")
format_dt(sig_uc[["sig_novel_500kb"]], "EUR_UC_500k.txt")
format_dt(sig_ibd[["sig_novel_500kb"]], "EUR_IBD_500k.txt")

format_dt(sig_eascd[["sig_novel_500kb"]], "EASEUR_CD_500k.txt")
format_dt(sig_easuc[["sig_novel_500kb"]], "EASEUR_UC_500k.txt")
format_dt(sig_easibd[["sig_novel_500kb"]], "EASEUR_IBD_500k.txt")


####### Read processed meta results ########
read_ex_to_list<- function(excel_file)  {
  sheets <- excel_sheets(excel_file)
  
  list <- lapply(sheets, function(sheet) {
    read_excel(excel_file, sheet = sheet)
  })
  
  names(list) <- sheets
  
  return(list)
}

sig_cd <- read_ex_to_list("EUR_UC_5e-08_SNP.xlsx")
sig_uc <- read_ex_to_list("EUR_UC_5e-08_SNP.xlsx")
sig_ibd <- read_ex_to_list("EUR_IBD_5e-08_SNP.xlsx")

sig_eascd<- read_ex_to_list("EASEUR_CD_5e-08_SNP.xlsx")
sig_easuc<- read_ex_to_list("EASEUR_UC_5e-08_SNP.xlsx")
sig_easibd<- read_ex_to_list("EASEUR_IBD_5e-08_SNP.xlsx")

####### Clumped results #########
eur<- "/nobackup/sbcs/lyul1/IBD/metal_v2/clumping/output_EUR.meta/"
eas.eur<- "/nobackup/sbcs/lyul1/IBD/metal_v2/clumping/output_EAS.EURmeta/EURref/"
eas<- "/nobackup/sbcs/lyul1/IBD/metal_v2/clumping/output_EAS.EURmeta/EASref/"

read_data<- function(dir, trait) {
  data<- fread(paste0(dir, trait),fill = T)
  data<- filter(data, data$CHR!="CHR")
  data<- filter(data, data$CHR!="")
  
  data$CHR<- as.integer(data$CHR)
  data$BP<- as.integer(data$BP)
  data$P<- as.numeric(data$P)
  
  data<- data %>% arrange(CHR, BP)
  
  return(data)
}
cd.eur<- read_data(eur, "EUR_CD_500k_all_clumped.clumped")
uc.eur<- read_data(eur, "EUR_UC_500k_all_clumped.clumped")
ibd.eur<- read_data(eur, "EUR_IBD_500k_all_clumped.clumped")
# eas eur meta / eur ref data
cd_euref.eas<- read_data(eas.eur, "EASEUR_CD_500k_all_clumped.clumped")
uc_euref.eas<- read_data(eas.eur, "EASEUR_UC_500k_all_clumped.clumped")
ibd_euref.eas<- read_data(eas.eur, "EASEUR_IBD_500k_all_clumped.clumped")
# eas eur meta / eas ref data
cd_earef.eas<- read_data(eas,"EASEUR_CD_500k_all_clumped.clumped")
uc_earef.eas<- read_data(eas,"EASEUR_UC_500k_all_clumped.clumped")
ibd_earef.eas<- read_data(eas,"EASEUR_IBD_500k_all_clumped.clumped")


cd.eur<- merge(cd.eur, sig_cd[["sig2"]][, c(5,13:17)], by = "SNP", all.x = T)
table(cd.eur$common)

uc.eur<- merge(uc.eur, sig_uc[["sig2"]][, c(5,13:17)], by = "SNP", all.x = T)
table(uc.eur$common)

ibd.eur<- merge(ibd.eur, sig_ibd[["sig2"]][, c(5,13:17)], by = "SNP", all.x = T)
table(ibd.eur$common)

cd_euref.eas<- merge(cd_euref.eas, sig_eascd[["sig2"]][, c(6,13:21)], by = "SNP", all.x = T)
table(cd_euref.eas$common)

uc_euref.eas<- merge(uc_euref.eas, sig_easuc[["sig2"]][, c(6,13:21)], by = "SNP", all.x = T)
table(uc_euref.eas$common)

ibd_euref.eas<- merge(ibd_euref.eas, sig_easibd[["sig2"]][, c(6,13:21)], by = "SNP", all.x = T)
table(ibd_euref.eas$common)

cd_earef.eas<- merge(cd_earef.eas, sig_eascd[["sig2"]][, c(6,13:21)], by = "SNP", all.x = T)
table(cd_earef.eas$common.EAS)

uc_earef.eas<- merge(uc_earef.eas, sig_easuc[["sig2"]][, c(6,13:21)], by = "SNP", all.x = T)
table(uc_earef.eas$common.EAS)

ibd_earef.eas<- merge(ibd_earef.eas, sig_easibd[["sig2"]][, c(6,13:21)], by = "SNP", all.x = T)
table(ibd_earef.eas$common.EAS)

# lead variants check within 500kb
window<- 500000
check_lead_var <- function(clumped, meta_res, window) {
  
  #clumped<- filter(clumped, clumped$common == "common") #EUR ref
  clumped<- filter(clumped, clumped$common.EAS == "common") #EAS ref
  clumped<- clumped %>% arrange(CHR, BP)
  
  vars <- c()  
  
  for (i in 1:nrow(clumped)) {
    var <- clumped[i, ]
    
    # check if any variants are within 500kb of the lead variant on the same chr
    nearby <- clumped %>%
      filter(CHR == var$CHR, 
             BP >= var$BP - window, 
             BP <= var$BP + window, 
             BP != var$BP)
    
    if (nrow(nearby) > 0) {
      
      result <- data.frame(Lead = var, Nearby = nearby)
      
    } else {
      # if no nearby variants, create a row with NA for the Nearbycolumns
      na_row <- var
      na_row[ , ] <- NA  # Set all values in the nearby columns to NA
      result <- data.frame(Lead = var, Nearby = na_row)
    }
    
    vars<- rbind(vars, result)
    
  }
  
  var.all<- vars %>% arrange(Lead.CHR, Lead.BP)
  # keep those without nearby variants
  lead.var.noNearby <- var.all %>% filter(is.na(Nearby.SNP)) # %>% select(, c(1:17)) 
  
  # keep those with nearby variants
  nearby.var <- var.all %>% filter(!is.na(Nearby.SNP))
  
  # identify reciprocal pairs (var1-var2 and var2-var1) and remove one of them
  nearby.var <- nearby.var %>% 
    mutate(pair = paste0(pmin(Lead.SNP, Nearby.SNP), "-", pmax(Lead.SNP, Nearby.SNP)))  %>%
    distinct(pair, .keep_all = TRUE)  
  
  nearby.var <- nearby.var %>%
    filter(!Lead.SNP %in% Nearby.SNP) %>% arrange(Lead.CHR, Lead.BP)
  
  # distinct snp
  nearby.var.distinct <- nearby.var %>% distinct(Lead.SNP, .keep_all = TRUE) %>% select(, -c(pair)) 
  
  lead.var<- rbind(lead.var.noNearby, nearby.var.distinct) %>% arrange(Lead.CHR, Lead.BP)
  
  lead.var.clean<- lead.var %>% select(, c(1,2,4))
  colnames(lead.var.clean)<- c("SNP", "CHR", "BP")
  lead.var.clean<- merge(lead.var.clean, meta_res[,c(1:11,13)], by = c("CHR", "BP"), all.x = T) %>% arrange(CHR, BP)
  
  return(list(LeadVariants.clean = lead.var.clean, LeadVariants = lead.var, NearbyVariants = nearby.var, Lead.noNearby = lead.var.noNearby, Raw = var.all))

  }

#
lead_var.cd <- check_lead_var(cd.eur, sig_cd[["sig_novel_500kb"]], window)
lead_var.uc <- check_lead_var(uc.eur, sig_uc[["sig_novel_500kb"]], window)
lead_var.ibd <- check_lead_var(ibd.eur, sig_ibd[["sig_novel_500kb"]], window)

lead_var.cd_euref.eas <- check_lead_var(cd_euref.eas, sig_eascd[["sig_novel_500kb"]], window)
lead_var.uc_euref.eas <- check_lead_var(uc_euref.eas, sig_easuc[["sig_novel_500kb"]], window)
lead_var.ibd_euref.eas <- check_lead_var(ibd_euref.eas, sig_easibd[["sig_novel_500kb"]], window)

lead_var.cd_earef.eas <- check_lead_var(cd_earef.eas, sig_eascd[["sig_novel_500kb"]], window)
lead_var.uc_earef.eas <- check_lead_var(uc_earef.eas, sig_easuc[["sig_novel_500kb"]], window)
lead_var.ibd_earef.eas <- check_lead_var(ibd_earef.eas, sig_easibd[["sig_novel_500kb"]], window)

# write results to an excel
wr_tables.lead <- function(lists, traits) {
  wb <- createWorkbook()
  
  for (name in names(lists)) {
    addWorksheet(wb, sheetName = name)
    writeData(wb, sheet = name, x = lists[[name]])
  }
  
  saveWorkbook(wb, paste0(traits, "_5e-08_SNP_Novel.xlsx"), overwrite = TRUE)
}
wr_tables.lead(lead_var.cd, "EUR_CD")
wr_tables.lead(lead_var.uc, "EUR_UC")
wr_tables.lead(lead_var.ibd, "EUR_IBD")

wr_tables.lead(lead_var.cd_euref.eas, "EASEUR_CD.euref")
wr_tables.lead(lead_var.uc_euref.eas, "EASEUR_UC.euref")
wr_tables.lead(lead_var.ibd_euref.eas, "EASEUR_IBD.euref")

wr_tables.lead(lead_var.cd_earef.eas, "EASEUR_CD.earef")
wr_tables.lead(lead_var.uc_earef.eas, "EASEUR_UC.earef")
wr_tables.lead(lead_var.ibd_earef.eas, "EASEUR_IBD.earef")

### overlap between EUR meta and EASEUR meta #####
ovl.cd<- merge(lead_var.cd[["LeadVariants.clean"]], lead_var.cd_euref.eas[["LeadVariants.clean"]], by = "SNP.x", all.y = T, all.x = T) %>% arrange(CHR.y, BP.y)
ovl.uc<- merge(lead_var.uc[["LeadVariants.clean"]], lead_var.uc_euref.eas[["LeadVariants.clean"]], by = "SNP.x", all.x = T, all.y = T) %>% arrange(CHR.y, BP.y)
ovl.ibd<- merge(lead_var.ibd[["LeadVariants.clean"]], lead_var.ibd_euref.eas[["LeadVariants.clean"]], by = "SNP.x", all.x = T, all.y = T) %>% arrange(CHR.y, BP.y)

ovl.cd1<- merge(lead_var.cd[["LeadVariants.clean"]], lead_var.cd_earef.eas[["LeadVariants.clean"]], by = "SNP.x", all.y = T, all.x = T) %>% arrange(CHR.y, BP.y)
ovl.uc1<- merge(lead_var.uc[["LeadVariants.clean"]], lead_var.uc_earef.eas[["LeadVariants.clean"]], by = "SNP.x", all.x = T, all.y = T) %>% arrange(CHR.y, BP.y)
ovl.ibd1<- merge(lead_var.ibd[["LeadVariants.clean"]], lead_var.ibd_earef.eas[["LeadVariants.clean"]], by = "SNP.x", all.x = T, all.y = T) %>% arrange(CHR.y, BP.y)

list <- list(eur.cd = ovl.cd, eur.uc =ovl.uc, eur.ibd =ovl.ibd, eur.cd.eas =ovl.cd1, eur.uc.eas= ovl.uc1, eur.ibd.eas= ovl.ibd1)
wb <- createWorkbook()
for (name in names(list)) {
  addWorksheet(wb, sheetName = name)
  writeData(wb, sheet = name, x = list[[name]])  
}

saveWorkbook(wb, "EASEURmeta.compare.xlsx", overwrite = TRUE)
