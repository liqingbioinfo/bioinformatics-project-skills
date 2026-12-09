# Author: Qing Li 
# Last update date: 20240604
import numpy as np
import pandas as pd
import scipy.stats as stats
import warnings
import re
import os
import sys


#-------------------
#Add counts to TPM, 
#-------------------
#Function adpated from the following references: 
#https://www.biostars.org/p/171766/
#https://gist.github.com/slowkow/c6ab0348747f86e2748b#file-counts_to_tpm-r-L44  
#https://support.bioconductor.org/p/91218/
#exon_length_df=pd.read_csv("/work/long_lab/qli/ref/gencode/gencode.v26_v19.annotation.exon.gene.size.GeneSymbol.csv") 

def cpm2tpm(cpm_df, sample_name):
    """
    def deseq2_cpm(counts_df):
        #Calculate CPM normalized by DESeq size factors
        cpm_df = counts_df/counts_df.sum(axis=0)*1e6
        s = deseq2_size_factors(cpm_df)
        return cpm_df / s
    """
    result=cpm_df/1e6
    sample_reads = result.loc[:, sample_name].copy()
    gene_len = result.loc[:, ['Length']]
    rate = sample_reads.values / gene_len.values
    tpm = rate / np.sum(rate, axis=0).reshape(1, -1) * 1e6
    tpm = tpm.round(2)
    return pd.DataFrame(data=tpm, columns=sample_name)
    

def counts2tpm(count_df, sample_name):
    """
    convert read counts to TPM (transcripts per million)
    :param df: a dataFrame contains the result coming from featureCounts
    :param sample_name: a list, all sample names, same as the result of featureCounts
    :return: TPM
    """
    result = count_df  #Genes as rows and Samples as columns
    sample_reads = result.loc[:, sample_name].copy()
    gene_len = result.loc[:, ['Length']]
    rate = sample_reads.values / gene_len.values
    tpm = rate / np.sum(rate, axis=0).reshape(1, -1) * 1e6
    tpm = tpm.round(2)
    return pd.DataFrame(data=tpm, columns=sample_name)

    
def counts_to_tpm(count_df, gene_length_df):
    '''
    Calculate RPK: Divide the read count for each gene by its length in kilobases (kb).
    Calculate Total RPK: Sum the RPK values for all genes in a cell.
    Calculate TPM: Divide each gene's RPK value by the total RPK for the cell and multiply by 1,000,000.
    sample_count_matrix = ct_expr_nona.iloc[:, sample_index:].copy()
    gene_len = ct_expr_nona.loc[:, ['Length']]
    '''
    # Step 1: Calculate RPK (Reads Per Kilobase)
    gene_length_kb = gene_length_df['Length'] / 1000  # convert bp to kb
    rpk = count_df.div(gene_length_kb, axis=0)  # divide each row (gene) by its length
    # Step 2: Calculate Total RPK per sample
    total_rpk = rpk.sum(axis=0)
    # Step 3: Calculate TPM
    tpm = rpk.div(total_rpk, axis=1) * 1e6
    tpm = tpm.round(2)
    return tpm      
    
    
	
def get_gene_annotation(gene_annot_file_name, feature):
    # Read the gene annotation file
    gene_df = pd.read_csv(gene_annot_file_name, comment="#", header=None, sep="\t", dtype=str, engine='python')
    # Filter for rows where the third column equals "gene"
    gene_df1 = gene_df[gene_df[2] == feature]
    # Extract the gene_id (ENSG) and gene_name using regular expressions
    geneid = gene_df1[8].apply(lambda x: re.search(r"ENSG\d+\.\d+", x).group() if re.search(r"ENSG\d+\.\d+", x) else None)
    transid = gene_df1[8].apply(lambda x: re.search(r"ENST\d+\.\d+", x).group() if re.search(r"ENST\d+\.\d+", x) else None)
    genename = gene_df1[8].apply(lambda x: re.search(r"gene_name (\S+);", x).group(1) if re.search(r"gene_name (\S+);", x) else None)
    genetype =  gene_df1[8].apply(lambda x: re.search(r"gene_type (\S+);", x).group(1) if re.search(r"gene_type (\S+);", x) else None)
    # Create the final dataframe with the required columns
    gene_used = pd.DataFrame({
        "geneid": geneid,
        "transid": transid,
        "genename": genename,
        "gene_type": genetype,
        "chr": gene_df1[0],
        "start": gene_df1[3],
        "end": gene_df1[4],
        "anno": gene_df1[2],
        "direction": gene_df1[6]})
    gene_used["transid"] = gene_used["transid"].str.replace("\"", "")
    gene_used["genename"] = gene_used["genename"].str.replace("\"", "")
    gene_used["gene_type"] = gene_used["gene_type"].str.replace("\"", "")
    return gene_used


def binary_search(a, x, lo=0, hi=None):
    if hi is None:
        hi = len(a)
    while lo < hi:
        mid = (lo+hi)//2
        midval = a[mid]
        if midval < x:
            lo = mid+1
        elif midval > x: 
            hi = mid
        else:
            return mid
    return mid
    
def get_startList_and_startEndDict(bedfile,header=True):
    chr_pos_start_lists=[]
    chr_pos_start_lists_sorted=[]
    chr_pos_start_end_dict={}
    for i in range(22):
        chr_pos_start_lists.append(list())

    f=open(bedfile,"r")
    if header:
        f.readline()
    line=f.readline().strip()
    while line:
        if "chrX" not in line and "chr23" not in line and "23" not in line:
            line_arr = line.split("\t")
            if "chr" in line_arr[0] or "CHR" in line_arr[0]:
                chr_=int(re.search(r'\d{1,2}',line_arr[0]).group())
            else:
                chr_=int(line_arr[0])
            chr_pos_start_lists[chr_-1].append(int(line_arr[1]))
            key=str(chr_)+"_"+line_arr[1]
            chr_pos_start_end_dict[key]=key+"_"+line_arr[2]
        line=f.readline().strip()
    f.close()
    
    for i in range(22):
        chr_pos_start_lists_sorted.append(sorted(chr_pos_start_lists[i]))
        
    return chr_pos_start_lists_sorted,chr_pos_start_end_dict


def number_SNPs_in_out_of_func_regions(target_SNPs_set,bedfile):

    flank=0
    SNP_in_func_regions=[]
    SNP_outof_func_regions=[]
    
    chr_pos_start_lists_sorted,chr_pos_start_end_dict = get_startList_and_startEndDict(bedfile)
    for snp in target_SNPs_set:
        snp_arr = snp.split("_")
        if "chr" in snp_arr[0] or "CHR" in snp_arr[0]:
            re_res = re.search(r'\d{1,2}',snp_arr[0])
            if re_res:
                chr_=str(re_res.group())
            else: ##This snp does not from autosomes, skip. 
                continue
        else:
            chr_=str(snp_arr[0])
        
        pos = snp_arr[1]
        if not chr_=="23":
            chr_tmp=chr_pos_start_lists_sorted[int(chr_)-1]
            pos_index = binary_search(chr_tmp,int(pos))
            if pos_index >0:
                front_start = chr_tmp[pos_index-1]
            else:
                front_start = chr_tmp[pos_index]
            behind_start = chr_tmp[pos_index]

            front_start_end = chr_pos_start_end_dict.get(chr_+"_"+str(front_start))
            behind_start_end = chr_pos_start_end_dict.get(chr_+"_"+str(behind_start))

            ##check if the pos is located in the front or behind gene
            _,fs,fe=front_start_end.split("_")
            _,bs,be=behind_start_end.split("_")

            if (int(pos)<=int(fe) and int(pos)>=int(fs)) or (int(pos)<=int(be) and int(pos)>=int(bs)):
                SNP_in_func_regions.append(snp)
#                 print(snp,fs,fe,bs,be)
            else:
                SNP_outof_func_regions.append(snp)  
#         else:
#             print(snp)
    return SNP_in_func_regions,SNP_outof_func_regions    