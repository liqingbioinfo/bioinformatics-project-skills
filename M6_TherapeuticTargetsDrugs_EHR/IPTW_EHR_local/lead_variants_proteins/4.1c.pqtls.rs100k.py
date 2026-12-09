import sys
import os
import pandas as pd
import numpy as np
import json
import matplotlib
import pickle
import xlrd
import re
from multiprocessing import Pool
import multiprocessing as mp
from statsmodels.stats.multitest import fdrcorrection


all_proteins=pd.read_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/PQTLS/SixCancersIndexVariants_PQTLs_sig_surrogate_20230508.csv")
sig_proteins=all_proteins[all_proteins["Below_Pcutoff"]==True]
sig_proteins.reset_index(inplace=True)

meta_files=["aa","ab","ac","ad","ae","af","ag","ah","ai","aj","ak","al","am","an","ao",
        "ap","aq","ar","as","at","au","av","aw","ax","ay","az","ba","bb","bc",
        "bd","be","bf","bg","bh","bi"]

ts_col_index=list(sig_proteins.columns).index("Cancers")
gene_name_col_index=list(sig_proteins.columns).index("Gene_Name")
rs_pos_col_index=list(sig_proteins.columns).index("Pos")


flank=100000       
for meta_file in meta_files:
    print(meta_file)    
    pqtl_df = pd.read_csv("/work/long_lab/qli/Proteomics/meta_res_removenoncommon/x"+meta_file,sep="\t")
    pqtl_df.rename(columns={"A1":"A1_pQTL","Tag":"Tag_pQTL"},inplace=True)

    for row_index in range(sig_proteins.shape[0]):
        ts=sig_proteins.iloc[row_index, ts_col_index]
        gene_name=sig_proteins.iloc[row_index, gene_name_col_index]
        rs_pos = str(sig_proteins.iloc[row_index, rs_pos_col_index])
        
        final_pqtls_df = pqtl_df[(pqtl_df["Gene_Name"]==gene_name) | (pqtl_df["entrezgenesymbol"]==gene_name)]
        final_pqtls_df["ImpMAF"]=final_pqtls_df["ImpMAF"].astype("str")
        final_pqtls_df_refine=final_pqtls_df[~final_pqtls_df["ImpMAF"].str.contains("nocommon")]
        final_pqtls_df_refine=final_pqtls_df[~final_pqtls_df["ImpMAF"].str.contains("-1.0")]
        final_pqtls_df_refine["Chrom"]=final_pqtls_df_refine["Chrom"].astype("str")
        final_pqtls_df_refine["Chrom"]=final_pqtls_df_refine["Chrom"].str.replace("chr","")
        final_pqtls_df_refine["Pos"]=final_pqtls_df_refine["Pos"].astype("str")
        final_pqtls_df_refine=final_pqtls_df_refine[~final_pqtls_df_refine["Pos"].str.contains("nocommon")]
        
        final_pqtls_df_refine["variant_id"]=final_pqtls_df_refine[['Chrom', 'Pos', 'otherAllele', 'effectAllele',]].agg('_'.join, axis=1)
        final_pqtls_df_refine.drop_duplicates(subset=['variant_id'],inplace=True)
        final_pqtls_df_refine.dropna(inplace=True)

        rs_pos_upstream = max(int(rs_pos)-flank, 0)
        rs_pos_downstream = int(rs_pos)+flank
        final_pqtls_df_refine["Pos"]=final_pqtls_df_refine["Pos"].astype("int")
        final_pqtls_df_refine_inflank = final_pqtls_df_refine[(final_pqtls_df_refine["Pos"] >= rs_pos_upstream) & (final_pqtls_df_refine["Pos"] <=rs_pos_downstream)]
        #"Chr","SNP","Bp","A1","A2","Freq","Beta","se","p"
        final_pqtls_df_refine_inflank[["Chrom","Pos","otherAllele","effectAllele","variant_id","rsids","N","ImpMAF","meta_beta","meta_se","meta_Pvalue","Gene_Name"]].to_csv("/work/long_lab/qli/Proteomics/colocalization/gwas_pqtls_rs100k_tmp/"+ts+"/"+gene_name+"."+meta_file+".pqtls.csv",index=False)

###Merge results from 19 pQTLs files together for each protein
for row_index in range(sig_proteins.shape[0]):
    ts=sig_proteins.iloc[row_index, ts_col_index]
    gene_name=sig_proteins.iloc[row_index, gene_name_col_index]
    final_pqtls_df=pd.DataFrame()

    for meta_file in meta_files:
        one_p_qtls_df=pd.read_csv("/work/long_lab/qli/Proteomics/colocalization/gwas_pqtls_rs100k_tmp/"+ts+"/"+gene_name+"."+meta_file+".pqtls.csv")
        if (one_p_qtls_df.shape[0]>5):
            final_pqtls_df = pd.concat([final_pqtls_df,one_p_qtls_df])

    final_pqtls_df.drop_duplicates(subset=['variant_id'],inplace=True)
    final_pqtls_df.dropna(inplace=True)
    
    final_pqtls_df.to_csv("/work/long_lab/qli/Proteomics/colocalization/gwas_pqtls_rs100k/"+ts+"/"+gene_name+".all.pqtls.csv",index=False)