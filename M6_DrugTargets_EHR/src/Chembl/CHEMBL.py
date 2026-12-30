#!/usr/bin/env python
# coding: utf-8

# In[1]:


#pip install -U chembl_webresource_client


# In[4]:


#pip install polars


# In[1]:


import pandas as pd
import sys
from chembl_webresource_client.new_client import new_client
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


activity = new_client.activity
target = new_client.target
target_component = new_client.target_component
target_component
compound = new_client.compound_record
drug_indication = new_client.drug_indication
drug = new_client.drug
organism = new_client.organism


# In[8]:


organisms_data = list(organism.filter().only('l1', 'l2', 'l3', 'organism_name','oc_id', 'tax_id'))

organisms_df = pd.DataFrame(organisms_data)

print(organisms_df)


# In[9]:


# step 1, retrive the IBD relevant EFO terms
ibd_efo_id_list = ["EFO:0000729",
"EFO:1001293",
"EFO:0003872",
"EFO:0005628",
"EFO:0005622",
"EFO:1001294",
"EFO:0000384",
"EFO:1001295",
"EFO:0003767",
"EFO:0007149",
"EFO:1001223",
"EFO:0005629"]
#drug_indication_IBD = drug_indication.filter(efo_term='inflammatory bowel disease')
drug_indication_IBD = drug_indication.filter(efo_id__in=ibd_efo_id_list)
drug_indication_IBD_df = pd.DataFrame(list(drug_indication_IBD))

print(drug_indication_IBD_df)


# In[10]:


drug_indication_IBD_df.to_csv('drug_indication_IBD_efo.csv', index=False)


# In[11]:


# step 2: Extract unique molecule_chembl_id from drug_indication_IBD_df
molecule_chembl_ids = drug_indication_IBD_df['molecule_chembl_id'].unique()
molecule_chembl_ids


# In[12]:


# step 2: extract unique molecule_chembl_id from drug_indication_IBD_df
molecule_chembl_ids = drug_indication_IBD_df['molecule_chembl_id'].unique()
 # convert molecule_chembl_ids to a list
molecule_chembl_ids = molecule_chembl_ids.tolist()

 # filter compound data for matching molecule_chembl_id (using __in)
compound_filtered = compound.filter(molecule_chembl_id__in=molecule_chembl_ids)

 # Fetch the data before checking if it's empty
try:
    compound_filtered_data = list(compound_filtered) #force the query to execute and fetch data
except TypeError as e:
    print(f"Error fetching data: {e}")
    # check NumPy arrays or other problematic data types in `compound_filtered`
    for item in compound_filtered:
        print(item)
        # add logic to handle specific problematic data types
    compound_filtered_data = [] #initialize as an empty list if fetching fails

 # check if compound_filtered_data is not empty
if compound_filtered_data:
    compound_filtered_df = pd.DataFrame(compound_filtered_data)
else:
    print("No compounds found for the given molecule_chembl_ids.")
    compound_filtered_df = pd.DataFrame()  # Create an empty DataFrame


# In[17]:


print(compound_filtered_df.head(10))
compound_filtered_df.to_csv('compound_filtered_data_IBD.csv', index=False)


# In[13]:


# step 3: Filter compound data for matching molecule_chembl_id (using __in)
activity_filtered = activity.filter(molecule_chembl_id__in=molecule_chembl_ids)

try:
    activity_filtered_data = list(activity_filtered) #force the query to execute and fetch data
except TypeError as e:
    print(f"Error fetching data: {e}")
    # check for NumPy arrays or other problematic data types in `compound_filtered`
    for item in activity_filtered:
        print(item)
        
    activity_filtered_data = [] #initialize as an empty list if fetching fails

if activity_filtered_data:
    activity_filtered_df = pd.DataFrame(activity_filtered_data)
else:
    print("No actitvities found for the given molecule_chembl_ids.")
    activity_filtered_df = pd.DataFrame()  # create an empty DataFrame


# In[ ]:


print(activity_filtered_df.head(10))
activity_filtered_df.to_csv('activity_filtered_data_IBD.csv', index=False)


# In[ ]:


# step 4: Filter drug data for matching molecule_chembl_id (using __in)
drug_filtered = drug.filter(molecule_chembl_id__in=molecule_chembl_ids)

try:
    drug_filtered_data = list(drug_filtered) #force the query to execute and fetch data
except TypeError as e:
    print(f"Error fetching data: {e}")
    # check for NumPy arrays or other problematic data types in `drug_filtered`
    for item in drug_filtered:
        print(item)
    
    drug_filtered_data = [] #initialize as an empty list if fetching fails

if drug_filtered_data:
    drug_filtered_df = pd.DataFrame(drug_filtered_data)
else:
    print("No compounds found for the given molecule_chembl_ids.")
    drug_filtered_df = pd.DataFrame()  # Create an empty DataFrame


# In[ ]:


print(drug_filtered_df.head(10))
drug_filtered_df.to_csv('drug_filtered_data_IBD.csv', index=False)


# In[3]:


# step 5: read in seprate filtered data and then merge them to get IBD specific targets
drug = pd.read_csv('drug_filtered_data_IBD.csv')
compound = pd.read_csv('compound_filtered_data_IBD.csv')
act = pd.read_csv('activity_filtered_data_IBD.csv', low_memory=False)
ibd = pd.read_csv("drug_indication_IBD_efo.csv")


# In[12]:


drug


# In[4]:


# merge datasets on 'molecule_chembl_id'
merged_data1 = ibd.merge(drug, on="molecule_chembl_id")
merged_data1


# In[5]:


merged_data2 = merged_data1.merge(compound, on="molecule_chembl_id")


# In[ ]:


merged_data3 = merged_data2.merge(act, on="molecule_chembl_id")


# In[17]:


print(merged_data3.head(10))
merged_data3.to_csv("IBD_targets.csv", index=False)


# In[16]:





# In[ ]:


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

# Step 2: Get distinct molecule_chembl_id entries
merged_data_human_1 = merged_data_human.drop_duplicates(subset=["molecule_chembl_id"])

# Step 3: Load gene symbol mapping
gene_symbol = pd.read_csv("TargetName_Gene_MAP.txt", sep="\t", header=None, names=["Target", "Gene_Symbol"])

# Extract target_chembl_id and GeneName
gene_symbol["target_chembl_id"] = gene_symbol["Target"].str.replace("Target: ", "", regex=True)
gene_symbol["GeneName"] = gene_symbol["Gene_Symbol"].str.replace("Gene Symbol: ", "", regex=True)
gene_symbol_cleaned = gene_symbol[["target_chembl_id", "GeneName"]]

# Step 4: Get unique gene mapping
gene_symbol_cleaned2 = gene_symbol_cleaned.drop_duplicates(subset=["target_chembl_id", "GeneName"])

# Step 5: Merge gene symbols into `merged_data_human_uni`
gene_symbol_cleaned_merged = merged_data_human_uni.merge(gene_symbol_cleaned2, on="target_chembl_id", how="left")

# Step 6: Fill missing GeneName with target_pref_name
gene_symbol_cleaned_merged["GeneName"] = gene_symbol_cleaned_merged["GeneName"].fillna(gene_symbol_cleaned_merged["target_pref_name"])

# Save output
gene_symbol_cleaned_merged.to_csv("IBD_targets_processed_human_uni_gene_symbol.csv", index=False)

# Step 7: Merge with drug names
drug_name = pd.read_csv("CHEMBL_ID_DRUG_NAME.csv")
gene_symbol_cleaned_merged_drug_name = gene_symbol_cleaned_merged.merge(drug_name, on="molecule_chembl_id", how="left")

# Save final output
gene_symbol_cleaned_merged_drug_name.to_csv("IBD_targets_processed_human_uni_gene_symbol_drug_name.csv", index=False)

