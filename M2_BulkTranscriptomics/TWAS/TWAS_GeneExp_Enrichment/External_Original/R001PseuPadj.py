import pandas as pd
import numpy as np
from statsmodels.stats import multitest
import sys

model_prefix=sys.argv[1]

df=pd.read_csv("./"+model_prefix+".TWAS")
nopseu=pd.read_csv("/work/long_lab/qli/ref/gencode/gencode.v26.annotation.gtf_nopseudogene",sep="\t",header=None)

df_nopseu=df[df["gene"].isin(set(nopseu.iloc[:,0]))]
df_nopseu_R001=df_nopseu[df_nopseu["pred_perf_r2"]>0.01]
reject, p_values_bf, _, _ = multitest.multipletests(df_nopseu_R001["pvalue"], method='bonferroni')
reject, p_values_fdr, _, _ = multitest.multipletests(df_nopseu_R001["pvalue"], method='fdr_bh')
df_nopseu_R001["pvalue_BF"]=list(p_values_bf)
df_nopseu_R001["pvalue_FDR"]=list(p_values_fdr)
df_nopseu_R001.to_csv("./"+model_prefix+".TWAS.nopseu.R001.padj.csv",index=False)