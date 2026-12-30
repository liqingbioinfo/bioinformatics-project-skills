#!/usr/bin/env python
# coding: utf-8

# pip install -U chembl_webresource_client

import os
os.getcwd()
# set output dir
from pathlib import Path
base = Path.cwd().parent if Path.cwd().name.lower() == 'chembl' else Path.cwd()
output_dir = Path(os.environ.get('CHEMBL_PROCESSED', base.parent / 'data' / 'processed')).resolve()
output_dir.mkdir(parents=True, exist_ok=True)
os.chdir(output_dir)

if not os.path.exists(output_dir):
    os.makedirs(output_dir)

import pandas as pd
import sys
from chembl_webresource_client.new_client import new_client

print(dir(new_client))


# Access activity data
activity = new_client.activity
#activities = activity.filter(standard_type="Ki")
#activities_df = pd.DataFrame(list(activities))

# Apply filters to the activity data (e.g., standard_type="Ki" and standard_value >= 5)
# acts = activity.filter(standard_type="Ki").filter(standard_value__gte=5)
# acts
# activities_df = pd.DataFrame(list(acts))

# Access target data
target = new_client.target
#target
#targets_df = pd.DataFrame(list(targets))
#targets_df.head()

# target_component
target_components = new_client.target_component
#target_components


# Access compound data
compound = new_client.compound_record
#compound
#compounds_df = pd.DataFrame(list(compounds))
#compounds_df.head()

# mechanism
mechanism = new_client.mechanism
#mechanism

drug_indication = new_client.drug_indication
#drug_indication

drug_indication_IBD = drug_indication.filter(efo_term='inflammatory bowel disease')
drug_indication_IBD_df = pd.DataFrame(list(drug_indication_IBD))
drug_indication_IBD_df.head()
#drug_indication_IBD_df_selected = drug_indication_IBD_df[['drugind_id', 'max_phase_for_ind', 'efo_term']]


drug_indication_CD = drug_indication.filter(efo_term='crohn disease')
drug_indication_CD_df = pd.DataFrame(list(drug_indication_CD))
print(drug_indication_CD_df.head())


#data = drug_indication[:100]
#selected_columns = [{'DRUGIND_ID': entry.get('drugind_id'),
#                     'MAX_PHASE_FOR_IND': entry.get('max_phase_for_ind'),
#                     'EFO_TERM': entry.get('efo_term')}
#                    for entry in data]
#selected_columns


# Extract molecule_chembl_id from drug_indication_IBD_df
chembl_ids = set(drug_indication_IBD_df['molecule_chembl_id'])


#  Filter compound and activity using list comprehensions or generator expressions
compound_filtered = [entry for entry in compound if entry['molecule_chembl_id'] in chembl_ids]
activity_filtered = [entry for entry in activity if entry['molecule_chembl_id'] in chembl_ids]

#  Convert filtered data to DataFrames for merging
compound_df = pd.DataFrame(compound_filtered)
activity_df = pd.DataFrame(activity_filtered)

#   Merge the DataFrames
merged_df = (
    drug_indication_IBD_df
    .merge(compound_df, on='molecule_chembl_id', how='inner')
    .merge(activity_df, on='molecule_chembl_id', how='inner')
)

#merged_df


# Extract target_chembl_id from activity_filtered
target_ids = set(entry['target_chembl_id'] for entry in activity_filtered)

# Filter the target dataset
target_filtered = [entry for entry in target if entry['target_chembl_id'] in target_ids]

# Convert filtered target data to DataFrame
target_df = pd.DataFrame(target_filtered)

# Merge target_df with merged_df on target_chembl_id
final_merged_df = merged_df.merge(target_df, on='target_chembl_id', how='inner')

# Display or save the final merged DataFrame
print(final_merged_df.head())

output_df = os.path.join(output_dir, "Drug_disease_target_merge_for_IBD.csv")
final_merged_df.to_csv(output_df, index=False)

