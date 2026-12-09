import sys
import os
import pandas as pd
import numpy as np
import json
import matplotlib
import pickle
import xlrd

df=pd.read_csv("/work/long_lab/qli/Proteomics/meta_res/xaa",sep="\t")

df_columns_list = list(df.columns)

target_cols=['Gene_Name','Chrom', 'Pos', 
             'rsids', 'effectAllele', 'otherAllele', 'Beta', 'Pval','SE.1', 'N', 'ImpMAF', 'meta_beta', 'meta_se',
             'meta_Pvalue', 'Tag']

target_cols_index=[df_columns_list.index(x) for x in target_cols]
REF_index=df_columns_list.index("REF")
ALT_index=df_columns_list.index("ALT")
effectAllele_index=df_columns_list.index("effectAllele")
otherAllele_index=df_columns_list.index("otherAllele")
ImpMAF_index=df_columns_list.index("ImpMAF")
Chrom_index=df_columns_list.index("Chrom")
rsids_index=df_columns_list.index("rsids")
N_index=df_columns_list.index("N")

surrogate_dict={"Gene_Name":"entrezgenesymbol",
                "Chrom":"CHROM",
                "Pos":"POS",
                "rsids":"ID",
                "effectAllele":"Counted_allele_in_regression",
                "Beta":"BETA",
                "Pval":"P",
                "SE.1":"SE"} #otherAllele can be REF or ALT, depends on results of effectAllele

##--> for files have lines with number of 39 columns
# suffix_list=["ab","ac","ae","af","ag","aj","al","am","an","ao",
        # "ap","aq","ar","as","at","au","av","aw","ax","ay","az","ba","bb","bc","be","bf","bg","bh"]

xaa_fr = open("/work/long_lab/qli/Proteomics/meta_res/xaa","r")
header = xaa_fr.readline()
xaa_fr.close()
suffix=sys.argv[1]

current_chr=1
EUR1000G = pd.read_parquet("/work/long_lab/qli/Proteomics/1000GEURGUO/hg38/"+str(current_chr)+".freq.parquet")
EUR1000G_rsids_list = list(EUR1000G["SNP"])
EUR1000G_rsids_list_extend=[]
for item in EUR1000G_rsids_list:
    if ";" in item:
        EUR1000G_rsids_list_extend.extend(item.split(";"))
    else:
        EUR1000G_rsids_list_extend.extend(item)
EUR1000G_rsids_set = set(EUR1000G_rsids_list_extend)



fw=open("/work/long_lab/qli/Proteomics/meta_res_removenoncommon/x"+suffix,"w")
log=open("/work/long_lab/qli/Proteomics/meta_res_removenoncommon/x"+suffix+".log","w")
with open("/work/long_lab/qli/Proteomics/meta_res/x"+suffix,"r") as fr:
    fw.write(header)
    line=fr.readline().strip()
    while line:
        line_list_raw = line.split("\t")
        
        #part I: correct column numbers
        if (len(line_list_raw)==39): 
            line_list= line_list_raw
        elif (len(line_list_raw)>39): ##reduce
            line_list=line_list_raw[:23]
            line_list.extend(["nocommon"]*(39-23-5))
            line_list.extend(line_list_raw[-5:]) #'meta_beta', 'meta_se','meta_Pvalue', 'Tag', 'Counted_allele_in_regression'
        else: ##add
            line_list=line_list_raw[:33]
            line_list.extend(["nocommon"]*(39-len(line_list_raw)))
            line_list.extend(line_list_raw[-5:]) #'meta_beta', 'meta_se','meta_Pvalue', 'Tag', 'Counted_allele_in_regression'
        
        #part II: correct contents    
        if (len(line_list)==39) and "nocommon" in line:
            surrogate=False
            if "nocommon" in line:
                for j in target_cols_index:
                    if ("nocommon" in line_list[j]) and (df_columns_list[j] in surrogate_dict.keys()):
                        surrogate_col_name=surrogate_dict.get(df_columns_list[j])
                        surrogate_col_content=line_list[df_columns_list.index(surrogate_col_name)]
                        line_list[j]=surrogate_col_content

                ##fill otherAllele basd on effectAllele
                if "nocommon" in line_list[otherAllele_index]:
                    REF=line_list[REF_index]
                    ALT=line_list[ALT_index]
                    effectAllele=line_list[effectAllele_index]
                    otherAllele=[REF if effectAllele==ALT else ALT][0]
                    line_list[otherAllele_index] = str(otherAllele)

                ##fill ImpMAF based on 1000G EUR MA
                if "nocommon" in line_list[ImpMAF_index]:
                    chr_raw=line_list[Chrom_index]
                    rsids=line_list[rsids_index]
                    chr_num=chr_raw.strip()
                    if "chr" in chr_raw:
                        chr_num=chr_raw.strip().replace("chr","")
                    
                    if(int(current_chr) != int(chr_num)):
                        current_chr=int(chr_num)
                        EUR1000G = pd.read_parquet("/work/long_lab/qli/Proteomics/1000GEURGUO/hg38/"+str(current_chr)+".freq.parquet")
                        
                        EUR1000G_rsids_list = list(EUR1000G["SNP"])
                        EUR1000G_rsids_list_extend=[]
                        for item in EUR1000G_rsids_list:
                            if ";" in item:
                                EUR1000G_rsids_list_extend.extend(item.split(";"))
                            else:
                                EUR1000G_rsids_list_extend.extend([item])
                        EUR1000G_rsids_set = set(EUR1000G_rsids_list_extend)
                        
                    if rsids in EUR1000G_rsids_set: 
                        rs_df = EUR1000G[EUR1000G["SNP"]==rsids]
                        ImpMAF=-1.0
                        rs_df_effectIsA1_otherIsA2 = rs_df[(rs_df["A1"]==str(line_list[effectAllele_index])) & (rs_df["A2"]==str(line_list[otherAllele_index]))]
                        rs_df_effectIsA2_otherIsA1 = rs_df[(rs_df["A1"]==str(line_list[otherAllele_index])) & (rs_df["A2"]==str(line_list[effectAllele_index]))]
                        if rs_df_effectIsA1_otherIsA2.shape[0]==1:
                            ImpMAF=float(list(rs_df_effectIsA1_otherIsA2["MAF"])[0])
                        elif rs_df_effectIsA2_otherIsA1.shape[0]==1:
                            ImpMAF=1 - float(list(rs_df_effectIsA2_otherIsA1["MAF"])[0])
                        line_list[ImpMAF_index] = str(ImpMAF)
                        surrogate=True
                        
                ##fill N with 35750
                if "nocommon" in line_list[N_index]:
                    line_list[N_index] = str(35350)

                if surrogate:     
                    log.write("Line after surrogation: "+ ",".join(line_list)+"\n")
                    
            fw.write("\t".join(line_list)+"\n")
        elif (len(line_list)==39):
            fw.write("\t".join(line_list)+"\n")
        else:
            print(line+" "+str(len(line_list)))
        line=fr.readline().strip()
fw.close()
log.close()
