library(dplyr)
library(tableone)
library(openxlsx)
Sys.setenv(TZ = "UTC")
library(lubridate)
library(writexl)
setwd("/data/sbcs/GuoLab/backup/lyul1/BioVU/WGS_DATA_COHORT")


agd<- read.csv("AGD_patients_data_v3.csv")
ibd<- read.csv("ibd_cohort.csv")
cra<- read.csv("cra_cohort.csv")
crc<- read.csv("crc_cohort.csv")

# calculate age
today <- Sys.Date()
birth_date <- as_date(agd$birthdate)
agd$age <- as.numeric(difftime(Sys.Date(), as.POSIXct(agd$birthdate, tz = "UTC"), units = "days")) / 365.25
write.csv(agd, "AGD_patients_data_v31.csv", row.names = F)

agd<- read.csv("AGD_patients_data_v31.csv")
## cases
 # IBD diagnosis, exclude prior cancers/CRA before IBD; family history of CRC/IBD; FAP and LS
ibd_case<- filter(agd, agd$earliest_ibd_date != "")
write.csv(ibd_case, "./cohort_ex_inc/ibd_case.csv", row.names = F)

#ibd_case$cra_before_ibd<- ifelse(ibd_case$earliest_adenoma_date == "" | ibd_case$earliest_adenoma_date >= ibd_case$earliest_ibd_date, 0, 1)
ibd_case$cra_before_ibd<- ifelse(ibd_case$earliest_adenoma_date != "" & ibd_case$earliest_adenoma_date < ibd_case$earliest_ibd_date, 1, 0)
ibd_case$cancer_before_ibd<- ifelse(ibd_case$earliest_cancer_date != "" & ibd_case$earliest_cancer_date < ibd_case$earliest_ibd_date, 1, 0)
#ibd_case$cancer_before_ibd<- ifelse(ibd_case$earliest_cancer_date == "" | ibd_case$earliest_cancer_date >= ibd_case$earliest_ibd_date, 0, 1)

ibd_case1<- filter(ibd_case, ibd_case$earliest_fh_ibd_date == "") %>% filter(earliest_fh_crc_date == "") %>%
  filter(earliest_fap_date == "") %>% filter(earliest_ls_date == "") 

ibd_case1<- filter(ibd_case1, ibd_case1$cancer_before_ibd == 0 & ibd_case1$cra_before_ibd == 0)
write.csv(ibd_case1, "./cohort_ex_inc/ibd_cases1.csv", row.names = F)

 # cra diagnosis, exclude prior cancers/IBD before CRA; family history of CRC/CRA; FAP & LS
cra_case<- filter(agd, agd$earliest_adenoma_date != "")
write.csv(cra_case, "./cohort_ex_inc/cra_cases.csv", row.names = F)

#cra_case$ibd_before_cra<- ifelse(cra_case$earliest_ibd_date == "" | cra_case$earliest_ibd_date >= cra_case$earliest_adenoma_date, 0, 1)
cra_case$ibd_before_cra<- ifelse(cra_case$earliest_ibd_date != "" & cra_case$earliest_ibd_date < cra_case$earliest_adenoma_date, 1, 0)
cra_case$cancer_before_cra<- ifelse(cra_case$earliest_cancer_date != "" & cra_case$earliest_cancer_date < cra_case$earliest_adenoma_date, 1, 0)
#cra_case$cancer_before_cra<- ifelse(cra_case$earliest_cancer_date == "" | cra_case$earliest_cancer_date >= cra_case$earliest_adenoma_date, 0, 1)

cra_case1<- filter(cra_case, cra_case$earliest_fh_adenoma_date == "") %>% filter(earliest_fh_crc_date == "") %>%
  filter(earliest_fap_date == "") %>% filter(earliest_ls_date == "") 

cra_case1<- filter(cra_case1, cra_case1$ibd_before_cra == 0 & cra_case1$cancer_before_cra == 0)
write.csv(cra_case1, "./cohort_ex_inc/cra_cases1.csv", row.names = F)

 # crc diagnosis, exclude prior cancers before CRC (6moth gap); family history of CRC, IBD, polyps; FAP & LS
crc_case<- filter(agd, agd$earliest_crc_date != "")
write.csv(crc_case, "./cohort_ex_inc/crc_cases.csv", row.names = F)

crc_case$earliest_cancer_date_6m <- ifelse(crc_case$earliest_cancer_date != "" & abs(as.Date(crc_case$earliest_cancer_date) -
          as.Date(crc_case$earliest_crc_date)) <= 183, crc_case$earliest_crc_date, crc_case$earliest_cancer_date)
crc_case$cancer_before_crc<- ifelse(crc_case$earliest_cancer_date_6m != "" & crc_case$earliest_cancer_date_6m >= crc_case$earliest_crc_date, 1, 0)

crc_case1<- filter(crc_case, crc_case$earliest_fh_ibd_date == "") %>% filter(earliest_fh_crc_date == "") %>% filter(earliest_fh_polyps_date == "") %>%
  filter(earliest_fap_date == "") %>% filter(earliest_ls_date == "") 

crc_case1<- filter(crc_case1, crc_case1$cancer_before_crc == 0)

write.csv(crc_case1, "./cohort_ex_inc/crc_cases1.csv", row.names = F)


## match controls from AGD datasets

# IBD controls; IBD-free & cancer-free
ibd_control<- filter(agd, agd$earliest_ibd_date == "" & agd$earliest_cancer_date == "")
# CRA controls; IBD-free & cancer-free & 1.	adenoma-free
cra_control<- filter(agd, agd$earliest_ibd_date == "" & agd$earliest_adenoma_date == "" & agd$earliest_cancer_date == "")
# CRC controls; cancer-free
crc_control<- filter(agd, agd$earliest_cancer_date == "")
write.csv(ibd_control, "./cohort_ex_inc/ibd_controls.csv", row.names = F)
write.csv(cra_control, "./cohort_ex_inc/cra_controls.csv", row.names = F)
write.csv(crc_control, "./cohort_ex_inc/crc_controls.csv", row.names = F)

create_sum_tb<- function(df, dis) {
  
  vars <- setdiff(colnames(df), c("FID", "IID", "person_id", "birthdate", "screen_colon_index_date", "earliest_adenoma_date", 
                                  "earliest_cancer_date", "earliest_ibd_date", "respiratory_index_date", "earliest_copd_date", "earliest_crc_date",
                                  "gi_general_index_date", "gi_general_non_ibd_index_date", "earliest_ibd_date", "respiratory_index_date",                 
                                  "earliest_copd_date", "earliest_fh_ibd_date", "earliest_fh_polyps_date", "earliest_fh_crc_date", 
                                  "earliest_fh_adenoma_date", "earliest_fap_date", "earliest_ls_date", "earliest_cancer_date_6m"
                                  ))
  #c("age", "gender", "race", "ethnicity", "prior_cancer", "smoking_status", "family_history")
  factorVars<- c("sex", "race", "ethnicity", "prior_cancer", "smoking_status", "family_history", 
                 "had_screen_colon", "had_gi_general", "had_gi_general_non_ibd", "had_respiratory_non_copd", 
                 "cra_before_ibd", "cancer_before_ibd", "ibd_before_cra", "cancer_before_cra", "cancer_before_crc")
  
  table1 <- CreateTableOne(vars = vars, data = df, factorVars = factorVars)
  
  cont_df <- print(table1[["ContTable"]], quote = FALSE, noSpaces = TRUE, printToggle = FALSE) %>% as.data.frame()
  cat_df  <- print(table1[["CatTable"]], quote = FALSE, noSpaces = TRUE, printToggle = FALSE) %>% as.data.frame()
  #meta_df  <- print(table1[["MetaData"]], quote = FALSE, noSpaces = TRUE, printToggle = FALSE) %>% as.data.frame()
  
  sum_list <- list(ContTable = cont_df, CatTable = cat_df)
  #write.xlsx(sum_list, file = paste0("./cohort_ex_inc/sum/sum_", dis, ".xlsx"), rowNames = TRUE)
  #return(sum_list)
  
  all_sum <- bind_rows(cont_df, cat_df)
  write.csv(all_sum, file = paste0("./cohort_ex_inc/sum/sum_all_", dis, ".csv"), row.names = T)
  
  return(all_sum)

}

sum_agd<- create_sum_tb(agd, "agd")

sum_ibd<- create_sum_tb(ibd_case, "ibd")
sum_cra<- create_sum_tb(cra_case, "cra")
sum_crc<- create_sum_tb(crc_case, "crc")

sum_ibd1<- create_sum_tb(ibd_case1, "ibd_cases")
sum_cra1<- create_sum_tb(cra_case1, "cra_cases")
sum_crc1<- create_sum_tb(crc_case1, "crc_cases")

sum_ibd_control<- create_sum_tb(ibd_control, "ibd_controls")
sum_cra_control<- create_sum_tb(cra_control, "cra_controls")
sum_crc_control<- create_sum_tb(crc_control, "crc_controls")

write.xlsx(list(AGD = sum_agd, all_ibd = sum_ibd, ibd_cases = sum_ibd1, all_cra = sum_cra, cra_cases = sum_cra1, 
                all_crc = sum_crc, crc_cases = sum_crc1, ibd_controls = sum_ibd_control, cra_controls = sum_cra_control,
                crc_control = sum_crc_control), 
           file = "./cohort_ex_inc/sum/sum_tab_cohort.xlsx", rowNames = TRUE)

