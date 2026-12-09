# library(remotes)
# install_github("chr1swallace/coloc",build_vignettes=TRUE)
suppressMessages(library("coloc"))
suppressMessages(library(dplyr))
suppressMessages(library(data.table))
suppressMessages(library(openxlsx))
args = commandArgs(trailingOnly=TRUE)

setwd("/nobackup/sbcs/lyul1/GWAS_SS/MBD")
output_dir<- "/nobackup/sbcs/lyul1/breast_density/Results/coloc/"
dir.create(output_dir, showWarnings = FALSE)

dataset <- "UKBPPP" #UKBPPP # sample sizes for pQTL (UKB=34557; deCODE=35559)

# read gwas
cancer_list=c("DA_MetaResultswInfo_20210609.txt","NDA_MetaResultswInfo_20210609.txt","PMD_MetaResultswInfo_20210609.txt")

cancer <- cancer_list[1] # as.numeric(args[1])
print(cancer)

ss.phenotype.raw <-as.data.frame(fread(paste0(cancer,".polyfun.tsv"))) # A2=NEA A1=EA freq=freqA1
ss.phenotype.raw$SNP <- as.character(ss.phenotype.raw$SNP)
ss.phenotype.raw$BETA <- as.numeric(ss.phenotype.raw$BETA)
ss.phenotype.raw$SE <- as.numeric(ss.phenotype.raw$SE)
colnames(ss.phenotype.raw)[3]<- "POS"
ss.phenotype.raw$maf <- ifelse(ss.phenotype.raw$A1FREQ < 0.05, 
                               ss.phenotype.raw$A1FREQ, 
                               1 - ss.phenotype.raw$A1FREQ)


# read in list of sign snp
sigloci <- read.xlsx("/nobackup/sbcs/lyul1/GWAS_SS/MBD/T1_sign_loci.xlsx", sheet = "loci") %>% 
  select(Trait, rs.ID, CHR, POSITION) %>% filter(Trait == "DA") # DA NDA PMD

# define a distance to select gwas regions around sig snps (+/-500kb)
distance <- 500000

# select regions around each significant snp
subgwas_list <- list()
for (i in 1:nrow(sigloci)) {
  snp <- sigloci[i, ]
  chr <- snp$CHR
  pos <- snp$POSITION
  
  gwas_region <- ss.phenotype.raw %>%
    filter(CHR == chr & POS >= (pos - distance) & POS <= (pos + distance))
  
  subgwas_list[[paste0(sigloci[i,2 ], "_GWASregion")]] <- gwas_region
}

# load pqtl data
list.protein<- paste0("/nobackup/sbcs/lyul1/pQTLs/", dataset) 
pqtl_list <-list.files(paste0("/nobackup/sbcs/lyul1/pQTLs/", dataset), pattern = "\\.txt$", full.names = TRUE) %>% lapply(., fread)
names(pqtl_list) <- list.files(paste0("/nobackup/sbcs/lyul1/pQTLs/", dataset)) %>% basename()

# loop through pqtl dataset and merge each pqtl dataset with gwas summary data by snp
merged_gwas_pqtl <- list()
for (i in 1:length(pqtl_list)) {
  
  ss.protein.0 <- pqtl_list[[i]]
  ss.protein.0 <- ss.protein.0[!duplicated(ss.protein.0$SNP), ]
  
  for (j in 1:length(subgwas_list)) {
    gwas_data <- subgwas_list[[j]]
    
    merged <- merge(ss.protein.0, gwas_data, by = "SNP", all=FALSE, suffixes=c("_pqtl","_gwas"))
    
    colnames <- paste0("Merged_", names(pqtl_list)[i], "_pQTL_", names(subgwas_list)[j])
    merged_gwas_pqtl[[colnames]] <- merged
  }
}


# run coloc for each pqtl- gwas pair 
coloc_result<- list()
for (i in 1:length(merged_gwas_pqtl)){
  
  merged_gwas_pqtl[[i]] <- merged_gwas_pqtl[[i]][!duplicated(merged_gwas_pqtl[[i]]$SNP), ]
  
  if (nrow(merged_gwas_pqtl[[i]]) == 0) {
    cat("Skipping merged dataset ", names(merged_gwas_pqtl)[i], " no overlap btw gwas region and pqtl. ")
    next
  }
  
  merged_gwas_pqtl[[i]]<- merged_gwas_pqtl[[i]][merged_gwas_pqtl[[i]]$P != 0, ]
  
  result <- coloc.abf(dataset1 = list(pvalues = merged_gwas_pqtl[[i]]$PVALUE, 
                                      snp = merged_gwas_pqtl[[i]]$SNP, 
                                      type = "quant", N = 24579), # 24579 (DA), 24689 (NDA), and 27900 (PMD). 
                      dataset2 = list(pvalues = merged_gwas_pqtl[[i]]$P, 
                                      snp = merged_gwas_pqtl[[i]]$SNP, 
                                      type = "quant", N = 34557), # (UKB=34557; deCODE=35559)
                      MAF = merged_gwas_pqtl[[i]]$maf)
  
  filtered_result<- result$results %>% filter(SNP.PP.H4 > 0.95)
  
  if (nrow(filtered_result) == 0){
    next
  }
  
  coloc_result[[paste0("colo_", names(merged_gwas_pqtl)[i])]] <- filtered_result
  
  # output results for coloc
  
  write.csv(filtered_result, file = file.path(output_dir, paste0("colo_",cancer, names(merged_gwas_pqtl)[i], ".csv")), row.names = FALSE)
  
}

