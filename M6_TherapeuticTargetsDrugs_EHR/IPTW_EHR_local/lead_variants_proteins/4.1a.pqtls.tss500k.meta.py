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

from pyliftover import LiftOver
lo=LiftOver('hg38','hg19')  #'hg19', 'hg38'

###Not necessary inlcude rs, but to keep consistence with gwas-pqtls analysis, we keep rs number for genes. One gene with different rs number should result in the same results.

sig_snp_protein_pairs=pd.read_csv("/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/meta/sixcancers.sig.snp-protein.csv")
sig_snp_protein_pairs_dropna=sig_snp_protein_pairs.dropna(subset=["Protein"])
sig_snp_protein_pairs_dropna["CHR"]=sig_snp_protein_pairs_dropna["CHR"].astype("str")
sig_snp_protein_pairs_dropna["CHR"]="chr"+sig_snp_protein_pairs_dropna["CHR"]
sig_snp_protein_pairs_dropna["pro_chr"]=sig_snp_protein_pairs_dropna[["Protein","CHR"]].agg("_".join,axis=1)
sig_snp_protein_pairs_dropna.reset_index(inplace=True)

ts_col_index=list(sig_snp_protein_pairs_dropna.columns).index("Cancers")
gene_name_col_index=list(sig_snp_protein_pairs_dropna.columns).index("Protein")
rs_pos_col_index=list(sig_snp_protein_pairs_dropna.columns).index("BP_HG19")
rs_col_index=list(sig_snp_protein_pairs_dropna.columns).index("rsID lead variant")
pro_chr_index=list(sig_snp_protein_pairs_dropna.columns).index("pro_chr")


genocode_v44=pd.read_csv("/work/long_lab/qli/ref/gencode/gencode.v44.basic.annotation.gene.protein_coding.1_22.csv")


flank=500000       
for row_index in range(sig_snp_protein_pairs_dropna.shape[0]):
    ts=sig_snp_protein_pairs_dropna.iloc[row_index, ts_col_index]
    if not os.path.exists("/work/long_lab/qli/Proteomics/colocalization/eqtls_pqtls_tss500k_meta/"+ts): 
        os.system("mkdir -p /work/long_lab/qli/Proteomics/colocalization/eqtls_pqtls_tss500k_meta/"+ts)
        
        
    gene_name=sig_snp_protein_pairs_dropna.iloc[row_index, gene_name_col_index]
    if gene_name in set(genocode_v44["gene_name"]):  #chr,start,end,stand,gene_name
        tss_pos_df = genocode_v44[genocode_v44["gene_name"]==gene_name]
        tss_pos_hg38=str(tss_pos_df.iloc[0,1]) #use start as tss pos as default
        if tss_pos_df.iloc[0,3]=="-":
            tss_pos_hg38=str(tss_pos_df.iloc[0,2]) #if tss is -, then use end as tss pos
        
        pro_chr = sig_snp_protein_pairs_dropna.iloc[row_index, pro_chr_index]
        rs=str(sig_snp_protein_pairs_dropna.iloc[row_index, rs_col_index])
        
        if ":" in tss_pos_hg38:
            tss_pos_hg38=tss_pos_hg38.split(":")[0]
        new = lo.convert_coordinate(tss_pos_df.iloc[0,0], int(tss_pos_hg38))
        if(len(new)>0):
            tss_pos = str(new[0][1])
            tss_pos_upstream = max(int(tss_pos)-flank, 0)
            tss_pos_downstream = int(tss_pos)+flank
            print(gene_name, tss_pos_upstream, tss_pos_downstream)
            
            if os.path.exists("/work/long_lab/qli/Proteomics/meta_res_hg19_rmnocommon_proteins_final/"+pro_chr+".csv"):
                pqtl_df_raw=pd.read_csv("/work/long_lab/qli/Proteomics/meta_res_hg19_rmnocommon_proteins_final/"+pro_chr+".csv")
                pqtl_df=pqtl_df_raw.dropna()
                print(gene_name+" "+str(pqtl_df.shape[0]))
                if int(pqtl_df.shape[0]) > 0:
                    pqtl_df["Poshg19"]=pqtl_df["Poshg19"].astype("int")
                    final_pqtls_df_refine_inflank = pqtl_df[(pqtl_df["Poshg19"]>=tss_pos_upstream) & (pqtl_df["Poshg19"]<=tss_pos_downstream)]
                    #"Chr","SNP","Bp","A1","A2","Freq","Beta","se","p"
                    final_pqtls_df_refine_inflank.to_csv("/work/long_lab/qli/Proteomics/colocalization/eqtls_pqtls_tss500k_meta/"+ts+"/"+gene_name+"."+rs+".pqtls.csv",index=False)
        else:
            print(gene_name+" "+tss_pos_hg38+" cannot be converted from hg38 to hg19")
    else:
        print(gene_name+" not found in gencode v44")