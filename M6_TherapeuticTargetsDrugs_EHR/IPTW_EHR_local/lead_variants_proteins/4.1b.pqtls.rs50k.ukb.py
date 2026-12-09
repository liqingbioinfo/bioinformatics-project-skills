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

sig_snp_protein_pairs=pd.read_csv("/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/SynapseUKB/sixcancers.sig.snp-protein.csv")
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

flank=50000       
for row_index in range(sig_snp_protein_pairs_dropna.shape[0]):
    ts=sig_snp_protein_pairs_dropna.iloc[row_index, ts_col_index]
    if not os.path.exists("/work/long_lab/qli/Proteomics/colocalization/gwas_pqtls_rs50k_ukb/"+ts): 
        os.system("mkdir -p /work/long_lab/qli/Proteomics/colocalization/gwas_pqtls_rs50k_ukb/"+ts)
    
    gene_name=sig_snp_protein_pairs_dropna.iloc[row_index, gene_name_col_index]
    rs_pos = str(sig_snp_protein_pairs_dropna.iloc[row_index, rs_pos_col_index])
    pro_chr = sig_snp_protein_pairs_dropna.iloc[row_index, pro_chr_index]
    rs=str(sig_snp_protein_pairs_dropna.iloc[row_index, rs_col_index])
    
    if ":" in rs_pos:
        rs_pos=rs_pos.split(":")[0]
    rs_pos_upstream = max(int(rs_pos)-flank, 0)
    rs_pos_downstream = int(rs_pos)+flank
    
    if os.path.exists("/work/long_lab/qli/Proteomics/UKB/Synapse_UKB/Eur_cis_1M_hg19_rs/"+pro_chr+".txt"):
        pqtl_df=pd.read_csv("/work/long_lab/qli/Proteomics/UKB/Synapse_UKB/Eur_cis_1M_hg19_rs/"+pro_chr+".txt")
        if int(pqtl_df.shape[0]) > 0:
            pqtl_df["GENPOShg19"]=pqtl_df["GENPOShg19"].astype("int")
            final_pqtls_df_refine_inflank = pqtl_df[(pqtl_df["GENPOShg19"]>=rs_pos_upstream) & (pqtl_df["GENPOShg19"]<=rs_pos_downstream)]
            #"Chr","SNP","Bp","A1","A2","Freq","Beta","se","p"
            final_pqtls_df_refine_inflank.to_csv("/work/long_lab/qli/Proteomics/colocalization/gwas_pqtls_rs50k_ukb/"+ts+"/"+gene_name+"."+rs+".pqtls.csv",index=False)
