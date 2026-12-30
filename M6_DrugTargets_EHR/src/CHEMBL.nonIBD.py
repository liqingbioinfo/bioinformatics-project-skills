#!/usr/bin/env python
# coding: utf-8

# In[1]:


# pip install -U chembl_webresource_client


# In[2]:


import pandas as pd
import sys
from chembl_webresource_client.new_client import new_client
import os
import csv

# In[3]:


from pathlib import Path
base = Path.cwd().parent if Path.cwd().name.lower() == 'chembl' else Path.cwd()
output_dir = Path(os.environ.get('CHEMBL_PROCESSED', base.parent / 'data' / 'processed')).resolve()
output_dir.mkdir(parents=True, exist_ok=True)
os.chdir(output_dir)
print(os.listdir('.'))


IBD_targets = set(pd.read_csv("IBD_targets_processed_human_uni_gene_symbol_drug_name.csv")["target_chembl_id"])

with open("nonIBD_targets_3.csv", "w", newline="") as outfile:
    writer = csv.writer(outfile)
    writer.writerow(["molecule_chembl_id", "target_chembl_id", "target_organism", "target_pref_name"])  # Header

    # Stream through ChEMBL activities to avoid excessive memory usage
    for activity in new_client.activity.all():
        target_chembl_id = activity.get("target_chembl_id")
        target_organism = activity.get("target_organism")
        target_pref_name = activity.get("target_pref_name")
        molecule_chembl_id = activity.get("molecule_chembl_id")

        # Filter: Keep only Homo sapiens targets that are NOT in IBD_targets
        #if target_organism == "Homo sapiens" and target_chembl_id not in IBD_targets:
        if target_organism == "Homo sapiens" and target_chembl_id and target_chembl_id not in IBD_targets:
            writer.writerow([molecule_chembl_id, target_chembl_id, target_organism, target_pref_name])



# In[4]:


#activity = new_client.activity


# In[5]:


#activity


# In[ ]:


#activity_df = pd.DataFrame(list(activity.all()))


# In[ ]:


#activity_df


# In[ ]:


#activity_df.to_csv("activity_all_data.csv", index = False)
# activity_df.to_parquet("activity_all_data.parquet", index=False)


# In[ ]:


#activity_df2 = activity_df[
 #   ["target_chembl_id", "target_organism", 
  #   "target_pref_name"]
#]

#activity_df2.to_csv("activity_target_id.csv", index=False)


# In[ ]:


#IBD_targets = pd.read_csv('IBD_targets_processed_human_uni_gene_symbol_drug_name.csv', low_memory=False)


# In[ ]:


#filter_overlap = activity_df2[~activity_df2["target_chembl_id"].isin(IBD_targets)["target_chembl_id"]]



# In[ ]:


#filter_overlap.to_csv("nonIBD_targets_2.csv", index = False)

