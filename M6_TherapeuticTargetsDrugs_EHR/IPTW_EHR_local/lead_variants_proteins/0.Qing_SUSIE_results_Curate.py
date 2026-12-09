#!/usr/bin/env python
# coding: utf-8

# In[3]:


import sys
import os
import pandas as pd
import numpy as np
import json
import matplotlib
import gzip


# ### Step 1: Add IBSS convergency [6.1 Add_IBSSConv.py]

# In[4]:


wk="/work/long_lab/qli/Proteomics/method/"
dis=sys.argv[1] #"prostate" #breast  
model = "SuSiE_500K_maxcal5_"+dis #SuSiE_500K_maxcal5_breast
annot="nonfunct"


# In[5]:
diseases_sample_size={"breast":228951,"lung":85716,"prostate":140306, "ovarian":63347, "pancreatic":14998}

'''Part 1: Add UKB 3M regions, identify indep'''

##UKB 500K regions
ukb_LD_regions_lists = []
for i in range(22):
    ukb_LD_regions_lists.append([])
ukb_LD_regions_br = gzip.open("/work/long_lab/qli/Proteomics/method/agg500K/ukb_regions_500K.tsv.gz","r")
ukb_LD_regions_br.readline()
line = ukb_LD_regions_br.readline().decode().strip()
while line:
    line_list=line.split("\t")
    chr_LD_regions="chr"+line_list[3]+".chr"+line_list[0]+"_"+line_list[1]+"_"+line_list[2] #chr2_160000001_163000001.chr2_161750001_162250001
    ukb_LD_regions_lists[int(line_list[0])-1].append(chr_LD_regions)
    line = ukb_LD_regions_br.readline().decode().strip()
ukb_LD_regions_br.close()

##UKB 500K 3M region match
dict_500K_3M={}
for j in range(len(ukb_LD_regions_lists)):
    for term in ukb_LD_regions_lists[j]:
        region_3M=term.split(".")[0]
        region_500K=term.split(".")[1]
        if region_500K not in dict_500K_3M:
            dict_500K_3M[region_500K]=region_3M

# ##500K region SUSIE converage info
converage_info = {} ##region:True OR False
for ukb_LD_region_per_chr in ukb_LD_regions_lists:
    for ukb_LD_region in ukb_LD_region_per_chr:
        if os.path.exists(wk+model+"/res/"+annot+"."+ukb_LD_region+".gz.log"):
            with open(wk+model+"/res/"+annot+"."+ukb_LD_region+".gz.log","r") as f:
                IBSS_converage="True"
                if "IBSS algorithm did not converge in 100 iterations" in f.read():
                    IBSS_converage="False"
            key=ukb_LD_region.split(".")[-1]
            converage_info[key]=IBSS_converage
            
##Output converage info
fw=open(wk+model+"/"+annot+".1_22.IBSSConv.txt","w")
with open(wk+model+"/"+annot+".1_22.txt","r") as fr:
    header=fr.readline().strip()
    fw.write(header+"\tIBSSConv\tUKB3MRegion\n")
    line=fr.readline().strip()
    while line:
        line_list = line.split("\t")
        tmp=line_list[-1].split(":")
        ukb_LD_region = "_".join(tmp[:2]).replace("-","_")
        if ukb_LD_region in converage_info.keys():
            fw.write(line+"\t"+converage_info.get(ukb_LD_region)+"\t"+dict_500K_3M.get(ukb_LD_region)+"\n")
        else:
            fw.write(line+"\tNan\n")
        line=fr.readline().strip()
fw.close()

#select credible sets
df = pd.read_csv(wk+model+"/"+annot+".1_22.IBSSConv.txt",sep="\t")
df_IBSSConv = df
df_IBSSConv_cs = df_IBSSConv[~df_IBSSConv["CREDIBLE_SET"].str.endswith(":0")]
df_IBSSConv_cs.to_csv(wk+model+"/"+annot+".1_22.IBSSConv.cs.txt",sep="\t",index=False)

#Add strong and moderate info, Signal
df=pd.read_csv(wk+model+"/"+annot+".1_22.IBSSConv.cs.txt",sep="\t")
df["CREDIBLE_SET"]=df["CREDIBLE_SET"].str.replace("-","_")
df["CREDIBLE_SET"]=df["CREDIBLE_SET"].str.replace(":","_")
df["finemapping_region_susie"]=df["CREDIBLE_SET"].map(lambda x:"_".join(x.split("_")[:-1]))
df["Signal_susie"]=df["CREDIBLE_SET"].map(lambda x:"Signal"+x.split("_")[-1])
df["P"]=df["P"].astype("float")
df["Confidence_signal_susie"] = df["P"].map(lambda x: 'strong' if x<1e-6 else 'moderate')
df.drop_duplicates(subset=["finemapping_region_susie", "SNP"],keep="first",inplace=True)

##keep the SUSIE signal with smaller number of variants for one variant. 
x = df.groupby(["SNP"]).nunique()
duplicate_snps = list(x[x["finemapping_region_susie"]==2].index)
for snp in duplicate_snps:
    if df[df["SNP"]==snp].shape[0]==2:
        snp_index1 = df[df["SNP"]==snp].index[0]
        snp_index2 = df[df["SNP"]==snp].index[1]
        credible_set1=df._get_value(snp_index1,"CREDIBLE_SET")
        credible_set2=df._get_value(snp_index2,"CREDIBLE_SET")
        shape1=df[df["CREDIBLE_SET"]==credible_set1].shape[0]
        shape2=df[df["CREDIBLE_SET"]==credible_set2].shape[0]
        if shape1>shape2:
            #delete credible_set1
            df.drop(df[df["CREDIBLE_SET"]==credible_set1].index, inplace=True)
        else:
            #delete credible_set2
            df.drop(df[df["CREDIBLE_SET"]==credible_set2].index, inplace=True)
        if(df[df["SNP"]==snp].shape[0]==1):
            print("Successfully curate SUSIE regions for "+snp)
        else:
            print("Double check SNP "+snp)

##Add indep and ccv Tag
df_index_variants = df.groupby(["finemapping_region_susie","Signal_susie"])['P']
tmp = df.assign(min=df_index_variants.transform(min))
indexVariants_indicator_list = list(tmp["P"]==tmp["min"])
indexVariants_list = ["indep" if x else "ccv" for x in indexVariants_indicator_list]
df["Tag"] = indexVariants_list
            
df.sort_values(["CHR","finemapping_region_susie","Signal_susie"]).to_csv(wk+model+"/"+dis+"_"+annot+"_SuSiE_500K_CS.IBSSConv.Signal.csv",index=False)


'''Part 2: Add LD/Dis for snps from the same UKB 3M regions'''
###Explore UKB pre-calcualted LD matrix
import scipy.sparse as sparse
def load_ld_npz(ld_prefix):

    #load the SNPs metadata
    gz_file = '%s.gz'%(ld_prefix)
    df_ld_snps = pd.read_table(gz_file, sep='\s+')
    df_ld_snps.rename(columns={'rsid':'SNP', 'chromosome':'CHR', 'position':'BP', 'allele1':'A1', 'allele2':'A2'}, inplace=True, errors='ignore')
    assert 'SNP' in df_ld_snps.columns
    assert 'CHR' in df_ld_snps.columns
    assert 'BP' in df_ld_snps.columns
    assert 'A1' in df_ld_snps.columns
    assert 'A2' in df_ld_snps.columns
    #df_ld_snps.index = df_ld_snps['CHR'].astype(str) + '.' + df_ld_snps['BP'].astype(str) + '.' + df_ld_snps['A2'] + '.' + df_ld_snps['A1']
    df_ld_snps.index = df_ld_snps['CHR'].astype(str) + '.' + df_ld_snps['BP'].astype(str) 

    #load the LD matrix
    npz_file = '%s.npz'%(ld_prefix)
    try:
        R = sparse.load_npz(npz_file).toarray()
        R += R.T
    except ValueError:
        raise IOError('Corrupt file: %s'%(npz_file))

    #create df_R and return it
    df_R = pd.DataFrame(R, index=df_ld_snps.index, columns=df_ld_snps.index)
    return df_R, df_ld_snps

df=pd.read_csv(wk+model+"/"+dis+"_"+annot+"_SuSiE_500K_CS.IBSSConv.Signal.csv")
df_indep = df[df["Tag"]=="indep"]
df_indep.reset_index(inplace=True)
previous_snp=str(df_indep._get_value(0,"CHR"))+"."+str(df_indep._get_value(0,"BP"))
previous_ukb_3M_region=df_indep._get_value(0,"UKB3MRegion")
snps_in_same_ukb_3M_region=[]
snps_in_same_ukb_3M_region.append(previous_snp)
PairWiseLD=[]
PairWiseDis=[]

row_index=1
while row_index < df_indep.shape[0]:
    current_snp=str(df_indep._get_value(row_index,"CHR"))+"."+str(df_indep._get_value(row_index,"BP"))
    current_ukb_3M_region=df_indep._get_value(row_index,"UKB3MRegion")
    
    if current_ukb_3M_region==previous_ukb_3M_region: ##Add snps to snps_in_same_ukb_3M_region list
        snps_in_same_ukb_3M_region.append(current_snp)
    else:
        #1. LD and Dis
        if len(snps_in_same_ukb_3M_region)>1: ##More than one snp in the region, calcualte LD scores for snps in snps_in_same_ukb_3M_region, update region,
            x,y= load_ld_npz("/work/long_lab/qli/Enformer_TFs/polyfun/LD_cache_hg19/"+previous_ukb_3M_region)
            y_index_set=set(list(y.index))
            PairWiseLD.append(np.nan)
            PairWiseDis.append(0)
            for snp_index in range(1,len(snps_in_same_ukb_3M_region)):
                snps_pairwise_ld=np.nan
                if (snps_in_same_ukb_3M_region[snp_index-1] in y_index_set) and (snps_in_same_ukb_3M_region[snp_index] in y_index_set):
                    snps_pairwise_ld = x.loc[snps_in_same_ukb_3M_region[snp_index-1],snps_in_same_ukb_3M_region[snp_index]]
                PairWiseLD.append(snps_pairwise_ld)
                PairWiseDis.append(int(snps_in_same_ukb_3M_region[snp_index].split(".")[-1])-int(snps_in_same_ukb_3M_region[snp_index-1].split(".")[-1]))
        else:
            PairWiseLD.append(np.nan)
            PairWiseDis.append(0)
        #2. Update info    
        previous_snp=current_snp
        previous_ukb_3M_region=current_ukb_3M_region
        snps_in_same_ukb_3M_region=[]
        snps_in_same_ukb_3M_region.append(previous_snp)

    row_index=row_index+1
 
if len(snps_in_same_ukb_3M_region)>1:
    x,y= load_ld_npz("/work/long_lab/qli/Enformer_TFs/polyfun/LD_cache_hg19/"+previous_ukb_3M_region)
    y_index_set=set(list(y.index))
    PairWiseLD.append(np.nan)
    PairWiseDis.append(0)
    for snp_index in range(1,len(snps_in_same_ukb_3M_region)):
        snps_pairwise_ld=np.nan
        if (snps_in_same_ukb_3M_region[snp_index-1] in y_index_set) and (snps_in_same_ukb_3M_region[snp_index] in y_index_set):
            snps_pairwise_ld = x.loc[snps_in_same_ukb_3M_region[snp_index-1],snps_in_same_ukb_3M_region[snp_index]]
        PairWiseLD.append(snps_pairwise_ld)
        PairWiseDis.append(int(snps_in_same_ukb_3M_region[snp_index].split(".")[-1])-int(snps_in_same_ukb_3M_region[snp_index-1].split(".")[-1]))
else:
    PairWiseLD.append(np.nan)
    PairWiseDis.append(0) 
    
print(len(PairWiseDis))
print(len(PairWiseLD))

if len(PairWiseDis) == df_indep.shape[0]:
    df_indep["PairWiseDis"]=PairWiseDis
    
if len(PairWiseLD) == df_indep.shape[0]:
    df_indep["PairWiseLD"]=PairWiseLD
    
df_indep.to_csv(wk+model+"/"+dis+"_"+annot+"_SuSiE_500K_CS.IBSSConv.Signal.Indep.Dis.LD.csv",index=False)