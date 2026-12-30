#!/usr/bin/env python
# coding: utf-8

# In[1]:


#pip install -U chembl_webresource_client


# In[4]:


#pip install polars


# In[1]:


import pandas as pd
import sys
#from chembl_webresource_client.new_client import new_client
import os
#import polars as pl


# In[2]:


from pathlib import Path
base = Path.cwd().parent if Path.cwd().name.lower() == 'chembl' else Path.cwd()
output_dir = Path(os.environ.get('CHEMBL_PROCESSED', base.parent / 'data' / 'processed')).resolve()
output_dir.mkdir(parents=True, exist_ok=True)
os.chdir(output_dir)
print(os.listdir('.'))


# In[7]:

drug = pd.read_csv('drug_filtered_data_IBD.csv')
compound = pd.read_csv('compound_filtered_data_IBD.csv')
act = pd.read_csv('activity_filtered_data_IBD.csv', low_memory=False)
ibd = pd.read_csv("drug_indication_IBD_efo.csv")


# merge datasets on 'molecule_chembl_id'
merged_data1 = ibd.merge(act, on="molecule_chembl_id")
# merged_data1

merged_data2 = merged_data1.merge(compound, on="molecule_chembl_id")

merged_data3 = merged_data2.merge(drug, on="molecule_chembl_id")


# print(merged_data3.head(10))
merged_data3.to_csv("IBD_targets.csv", index=False)


# In[16]:





# In[ ]:
merged_data3 = pd.read_csv('IBD_targets.csv')


# select relevant columns
merged_data = merged_data3[
    ["molecule_chembl_id", "drugind_id", "efo_id", "efo_term", 
     "max_phase_for_ind", "target_chembl_id", "target_organism", 
     "target_pref_name", "compound_key", "compound_name", 
     "first_approval", "max_phase", "synonyms", "withdrawn_flag"]
]

# filtering Homo sapiens
merged_data_human = merged_data[merged_data["target_organism"] == "Homo sapiens"]
merged_data_human.to_csv("IBD_targets_processed_human.csv", index=False)


# In[ ]:


merged_data_human = pd.read_csv("IBD_targets_processed_human.csv")

merged_data_human_uni = (
    merged_data_human
    .sort_values("molecule_chembl_id")
    .drop_duplicates(subset=["molecule_chembl_id", "target_chembl_id"])
)
merged_data_human_uni.to_csv("IBD_targets_processed_human_uni.csv", index=False)

#get distinct molecule_chembl_id entries
merged_data_human_1 = merged_data_human.drop_duplicates(subset=["molecule_chembl_id"])

#Load gene symbol mapping
gene_symbol = pd.read_csv("TargetName_Gene_MAP.txt", sep="\t", header=None, names=["Target", "Gene_Symbol"])

# Extract target_chembl_id and GeneName
gene_symbol["target_chembl_id"] = gene_symbol["Target"].str.replace("Target: ", "", regex=True)
gene_symbol["GeneName"] = gene_symbol["Gene_Symbol"].str.replace("Gene Symbol: ", "", regex=True)
gene_symbol_cleaned = gene_symbol[["target_chembl_id", "GeneName"]]

# Get unique gene mapping
gene_symbol_cleaned2 = gene_symbol_cleaned.drop_duplicates(subset=["target_chembl_id", "GeneName"])

# Merge gene symbols into `merged_data_human_uni`
gene_symbol_cleaned_merged = merged_data_human_uni.merge(gene_symbol_cleaned2, on="target_chembl_id", how="left")

#Fill missing GeneName with target_pref_name
gene_symbol_cleaned_merged["GeneName"] = gene_symbol_cleaned_merged["GeneName"].fillna(gene_symbol_cleaned_merged["target_pref_name"])


gene_symbol_cleaned_merged.to_csv("IBD_targets_processed_human_uni_gene_symbol.csv", index=False)

# Merge with drug names
drug_name = pd.read_csv("CHEMBL_ID_DRUG_NAME.csv")
gene_symbol_cleaned_merged_drug_name = gene_symbol_cleaned_merged.merge(drug_name, on="molecule_chembl_id", how="left")


gene_symbol_cleaned_merged_drug_name.to_csv("IBD_targets_processed_human_uni_gene_symbol_drug_name.csv", index=False)

