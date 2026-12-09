#conda activate tftwas
library(ACAT)
library(data.table)
library(dplyr)
args = commandArgs(trailingOnly=TRUE)

ts="colontrans"
CTlist=c("ABS","CT","EE","GOB","STM", "TAC","TUF")
CT=CTlist[as.numeric(args[1])]

x1_filename=paste0("/work/long_lab/qli/postdoc/MethExpr/Expr_CRC_EUR/hires54k_crc_eur_genes10k_SingleCellTPM_bulkTPM/TFTWAS_RES/CRC_EUR_",CT,".TWAS")
x2_filename=paste0("/work/long_lab/qli/postdoc/MethExpr/GTEx_SC_Bulk/hires54k_gtex_",ts,"_genes10k_SingleCellTPM_BulkTPM/TFTWAS_RES/GTEX_",ts,"_",CT,".TWAS")
x3_filename=paste0("/work/long_lab/qli/postdoc/MethExpr/Expr_CRC_ASIAN/hires54k_crc_asian_genes10k_SingleCellTPM_BulkTPM/TFTWAS_RES/CRC_ASIAN_",CT,".TWAS")

x1_df=as.data.frame(fread(x1_filename))
x2_df=as.data.frame(fread(x2_filename))
x3_df=as.data.frame(fread(x3_filename))

#keep genes with pred_perf_r2>0.01
x1_df = filter(x1_df, pred_perf_r2>0.01)
x2_df = filter(x2_df, pred_perf_r2>0.01)
x3_df = filter(x3_df, pred_perf_r2>0.01)

#add suffix
colnames(x1_df)=paste0(colnames(x1_df), "_EUR")
colnames(x2_df)=paste0(colnames(x2_df), "_GTEx") 
colnames(x3_df)=paste0(colnames(x3_df), "_ASIAN")

#rename gene names
names(x1_df)[names(x1_df) == "gene_name_EUR"] <- "gene_name"
names(x2_df)[names(x2_df) == "gene_name_GTEx"] <- "gene_name"
names(x3_df)[names(x3_df) == "gene_name_ASIAN"] <- "gene_name"

##merge two EUR dataframe p values toether
x1_x2_df = merge(x1_df, x2_df, by="gene_name", all = TRUE)
  
#Cannot have NAs in the p-values!, 
x1_x2_df <- x1_x2_df %>%
  rowwise() %>%
  mutate(META_EUR_P = ifelse(is.na(pvalue_EUR), pvalue_GTEx,
                      ifelse(is.na(pvalue_GTEx), pvalue_EUR,
                             ACAT(c(pvalue_EUR, pvalue_GTEx))))
  )

# merge EURs with Asian
x1_x2_x3_df = merge(x1_x2_df, x3_df, by="gene_name", all = TRUE)

x1_x2_x3_df <- x1_x2_x3_df %>%
  rowwise() %>%
  mutate(META_EUR_ASIAN_P = ifelse(is.na(META_EUR_P), pvalue_ASIAN,
                            ifelse(is.na(pvalue_ASIAN), META_EUR_P,
                                   ACAT(c(pvalue_ASIAN, META_EUR_P))))
  )

fwrite(x1_x2_x3_df, paste0("/work/long_lab/qli/postdoc/MethExpr/Manuscript_Tables_Figures/CRC_EUR_ASIAN_GTEX_META_",CT,".csv"))
