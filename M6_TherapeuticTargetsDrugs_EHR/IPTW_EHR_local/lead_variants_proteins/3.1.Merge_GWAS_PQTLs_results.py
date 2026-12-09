#!/usr/bin/env python
# coding: utf-8

import sys
import os
import pandas as pd
import numpy as np
import json
import matplotlib
import pickle
import xlrd

dis=sys.argv[1]

###Read IndexVariants file
IndexVariant_df = pd.read_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/"+dis+"_pQTLs_20230413_genesInFlank500k.csv")

meta_files=["aa","ab","ac","ad","ae","af","ag","ah","ai","aj","ak","al","am","an","ao",
        "ap","aq","ar","as","at","au","av","aw","ax","ay","az","ba","bb","bc",
        "bd","be","bf","bg","bh","bi"]
        
for meta_file in meta_files:
    pqtl_df = pd.read_csv("/work/long_lab/qli/Proteomics/meta_res_removenoncommon/x"+meta_file,sep="\t")
    pqtl_df.rename(columns={"A1":"A1_pQTL","Tag":"Tag_pQTL"},inplace=True)

    target_cols=['Gene_Name','Chrom', 'Pos',
           'Name', 'rsids', 'effectAllele', 'otherAllele', 'Beta', 'Pval',
           'minus_log10_pval', 'SE.1', 'N', 'ImpMAF', 'meta_beta', 'meta_se',
           'meta_Pvalue', 'Tag_pQTL','Counted_allele_in_regression']

    final_find_df=pd.DataFrame()
    for row_index in range(IndexVariant_df.shape[0]):
            gwas_df_index_variant = IndexVariant_df.iloc[row_index,5]
            pqtl_df_4_index_variant = pqtl_df[(pqtl_df["ID"]==gwas_df_index_variant) | (pqtl_df["rsids"]==gwas_df_index_variant)]
            pqtl_df_4_index_variant_refine_col = pqtl_df_4_index_variant[target_cols]
            #pqtl_df_4_index_variant_refine_col = pqtl_df_4_index_variant
            pqtl_df_4_index_variant_refine_col.index = [row_index]*pqtl_df_4_index_variant_refine_col.shape[0]
            final_find_df=pd.concat([final_find_df,pqtl_df_4_index_variant_refine_col])
        
        # Removed in 202302 as we no longer requires proteins locating in 500k nearby rs 
        # #print(row_index)
        # if not pd.isnull(IndexVariant_df.iloc[row_index,-3]):
            # # genes_in_flank_list = IndexVariant_df.iloc[row_index,-3].split(";")
            # # pqtl_df_genes_4_oneIndexVariant = pqtl_df[pqtl_df["Gene_Name"].isin(genes_in_flank_list)]
            # # pqtl_df_genes_4_oneIndexVariant_refine=pqtl_df_genes_4_oneIndexVariant[target_cols]
            # # pqtl_df_genes_4_oneIndexVariant_refine.rename(columns = {'Position':'Position.1'}, inplace = True)
            # # pqtl_df_genes_4_oneIndexVariant_refine.index = [row_index]*pqtl_df_genes_4_oneIndexVariant_refine.shape[0]
            # # final_find_df=pd.concat([final_find_df,pqtl_df_genes_4_oneIndexVariant_refine])
            
            # gwas_df_index_variant = IndexVariant_df.iloc[row_index,1]
            # pqtl_df_4_index_variant = pqtl_df[pqtl_df["ID"]==gwas_df_index_variant]
            
            # if ";" in IndexVariant_df.iloc[row_index,-3]:
                # genes_in_flank_list = IndexVariant_df.iloc[row_index,-3].split(";")
            # else:
                # genes_in_flank_list = list(IndexVariant_df.iloc[row_index,-3])
        
            # if len(genes_in_flank_list) > 0:
                # pqtl_df_4_index_variant_refine = pqtl_df_4_index_variant[pqtl_df_4_index_variant["Gene_Name"].isin(genes_in_flank_list)]
                # pqtl_df_4_index_variant_refine_col = pqtl_df_4_index_variant_refine[target_cols]
                # pqtl_df_4_index_variant_refine_col.index = [row_index]*pqtl_df_4_index_variant_refine_col.shape[0]
                # final_find_df=pd.concat([final_find_df,pqtl_df_4_index_variant_refine_col])

    final_df = IndexVariant_df.join(final_find_df)
    final_df.to_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/PQTLS/"+dis+"_IndexVariants_genes_PQTLs_surrogate_x"+meta_file+".csv",index=False)

  
###Merge results together
final_pqtls_df=pd.DataFrame()
for meta_file in meta_files:
    pqtls_sig_df = pd.read_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/PQTLS/"+dis+"_IndexVariants_genes_PQTLs_surrogate_x"+meta_file+".csv")
    final_pqtls_df=pd.concat([final_pqtls_df,pqtls_sig_df])
final_pqtls_df.to_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/PQTLS/"+dis+"_IndexVariants_genes_PQTLs_surrogate_all.csv",index=False)
    