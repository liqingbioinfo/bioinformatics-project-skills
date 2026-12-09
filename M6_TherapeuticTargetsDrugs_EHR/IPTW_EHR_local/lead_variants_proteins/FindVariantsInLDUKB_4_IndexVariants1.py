###Explore UKB pre-calcualted LD matrix
import numpy as np
import pandas as pd
import scipy.sparse as sparse
import sys
import os

##Binary search, bule if SNP BP is less than region start position
def bisearch(chr_ld_regions,BP):
    l=-1
    r=len(chr_ld_regions)
    while l+1!=r:
        m=(l+r)//2
        chr_,start,end = chr_ld_regions[m].split("_")
        if (int(start)<int(BP)):
            l=m
        else:
            r=m
    return chr_ld_regions[l]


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


### Load all UKBK LD matrix SNPs (3M)
import gzip
import re
ukb_LD_regions_lists = []
for i in range(22):
    ukb_LD_regions_lists.append([])
ukb_LD_regions_br = gzip.open("/work/long_lab/qli/Enformer_DTL/polyfun/ukb_regions.tsv.gz","r")
ukb_LD_regions_br.readline()
line = ukb_LD_regions_br.readline().decode().strip()
while line:
    line_list=line.split("\t")
    chr_LD_regions="chr"+line_list[0]+"_"+line_list[1]+"_"+line_list[2]
    ukb_LD_regions_lists[int(line_list[0])-1].append(chr_LD_regions)
    line = ukb_LD_regions_br.readline().decode().strip()
ukb_LD_regions_br.close()
   
### Find the most central LD blocks for 58 index variants
#strong_target_index_variant=pd.read_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/54missingSignalCCVsIndexVariants.csv")
### Find one LD blocks for 196 strong index variants
strong_target_index_variant=pd.read_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/NG2020_196_strong_index_variants.csv")[:40]
print(strong_target_index_variant.shape[0])

chrs = list(strong_target_index_variant['Chr'].astype('int').astype('str'))
positions=list(strong_target_index_variant['Positiona'].astype('str'))
ukb_ld_regions_res=[]
for i in range(len(chrs)):
    chr_ = chrs[i]
    position_ = positions[i]
    position_list=[]
    if ":" in position_:
        position_list.append(position_.split(":")[-1])
    else:
        position_list.append(position_)
    UKB_LD_regions=ukb_LD_regions_lists[int(chr_)-1]
    for pos in position_list:
        ukb_ld_regions_res.append(bisearch(UKB_LD_regions,pos))
strong_target_index_variant['ukb_ld_regions'] = ukb_ld_regions_res
    
# SNP_LD_df = pd.DataFrame(x[x['1.120896247']>0.8]['1.120896247'])
# SNP_LD_df
LD_cutoff=float(sys.argv[1])

ukb_ld_regions_highLD_variants=[]
os.chdir("/work/long_lab/qli/Enformer_TFs/polyfun/LD_cache_hg19/")
for i in range(strong_target_index_variant.shape[0]):
    x,y = load_ld_npz(strong_target_index_variant.iloc[i,-1])
    chr_=chrs[i]
    pos_ =positions[i] if ":" not in positions[i] else positions[i].split(":")[-1]
    key = chr_+"."+pos_
    if key in x.columns:
        highLD_variants=list(pd.DataFrame(x[x[key]>LD_cutoff][key]).index)
        #print(highLD_variants)
        #print(key,str(len(highLD_variants)))
        ukb_ld_regions_highLD_variants.append(highLD_variants)
    else:
        ukb_ld_regions_highLD_variants.append([])
        
strong_target_index_variant['variants_in_LD_higher_'+str(LD_cutoff)] = ukb_ld_regions_highLD_variants
#strong_target_index_variant.to_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/54missingSignalCCVsIndexVariants_UKBKLD"+str(LD_cutoff)+"Variants.csv",index=False)
strong_target_index_variant.to_csv("/work/long_lab/qli/Proteomics/Five_cancers_sumstats/NG2020_196_strong_index_variants_UKBKLD"+str(LD_cutoff)+"Variants1.csv",index=False)