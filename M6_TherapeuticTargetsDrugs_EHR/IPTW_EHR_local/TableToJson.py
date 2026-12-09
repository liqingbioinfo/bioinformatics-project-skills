import pandas as pd
import numpy as np 
import os
import scipy
import json


### druggable proteins for cancer indications or under clinical trial for cancer

cancers_list=["cancer", "neoplasm", "Tumors", "Carcinoma","glioma", "Glioblastoma", "leukemia","Lymphoma","myeloma", "Melanoma","Chondrosarcoma"]
cancers_list_upper=[ x.upper() for x in cancers_list]
pattern = '|'.join(cancers_list_upper)

protein_drug_pairs["MolecularName"]=protein_drug_pairs["MolecularName"].str.upper()
protein_drug_pairs["Drug Indications (DailyMed or Anatomical Therapeutical Chemical (ATC))"]=protein_drug_pairs["Drug Indications (DailyMed or Anatomical Therapeutical Chemical (ATC))"].str.upper()
protein_drug_pairs["Drug Indications (ClinicalTrials)"]=protein_drug_pairs["Drug Indications (ClinicalTrials)"].str.upper()
protein_drug_pairs["DailyMed_ATC_cancer"]=np.where(protein_drug_pairs["Drug Indications (DailyMed or Anatomical Therapeutical Chemical (ATC))"].str.contains(pattern, regex=True)==True, "TRUE", "FALSE")
protein_drug_pairs["ClinicalTrail_cancer"]=np.where(protein_drug_pairs["Drug Indications (ClinicalTrials)"].str.contains(pattern, regex=True)==True, "TRUE", "FALSE")
protein_drug_pairs["DailyMed or ATC or Clinical Trials For Cancer"]=np.where((protein_drug_pairs["DailyMed_ATC_cancer"]=="TRUE")|(protein_drug_pairs["ClinicalTrail_cancer"]=="TRUE"), "TRUE", "FALSE")




def cancer_protein_drugs_json(df):
    '''
    Return a json file for circle plots
    Input:
    - Dataframe
    Output:
    - Dictionary
    '''
    overall_list=[]
    for cancer in list(set(df["Cancer"])):
        per_cancer = df[df["Cancer"]==cancer]
        per_cancer_list=[]
        for protein in list(set(per_cancer["Protein"])):
            per_cancer_per_protein = per_cancer[per_cancer["Protein"]==protein]
            per_cancer_per_protein_list=[]
            for drug in list(set(per_cancer_per_protein["MolecularName"])):
                name=""
                value=""
                per_cancer_per_protein_per_drug = per_cancer_per_protein[per_cancer_per_protein["MolecularName"]==drug]
                if per_cancer_per_protein_per_drug.shape[0]>=1:
                    #drug present in mutiple drug database
                    name=drug
                    value=" ".join(list(per_cancer_per_protein_per_drug["Resources"]))
                else:
                    print(per_cancer_per_protein_per_drug)
                per_cancer_per_protein_list.append({"name":name, "value":value})
            per_cancer_list.append({"name":protein, "children":per_cancer_per_protein_list})
        overall_list.append({"name":cancer, "children":per_cancer_list})
    overall_dict={"name":"Cancer","children":overall_list}
    return(overall_dict)
	
def cancer_protein_drugs_instruction_json(df):
    '''
    Return a json file for circle plots
    Input:
    - Dataframe
    Output:
    - Dictionary
    '''
    overall_list=[]
    for cancer in list(set(df["Cancer"])):
        per_cancer = df[df["Cancer"]==cancer]
        per_cancer_list=[]
        for protein in list(set(per_cancer["Protein"])):
            per_cancer_per_protein = per_cancer[per_cancer["Protein"]==protein]
            per_cancer_per_protein_list=[]
            for drug in list(set(per_cancer_per_protein["MolecularName"])):
                name=""
                value=""
                per_cancer_per_protein_per_drug = per_cancer_per_protein[per_cancer_per_protein["MolecularName"]==drug]
                if per_cancer_per_protein_per_drug.shape[0]==1:
                    #drug present in mutiple drug database
                    name=drug
                    value="true" if (str(per_cancer_per_protein_per_drug.iloc[0,3]) in (["Approval","4","Patented"])) else "false"
                    indication_list=[]
                    if str(per_cancer_per_protein_per_drug.iloc[0,-5])!=str(np.nan):
                        indication_list.append({"name":str(per_cancer_per_protein_per_drug.iloc[0,-5]),"value":1})
                    if str(per_cancer_per_protein_per_drug.iloc[0,-4])!=str(np.nan):
                        indication_list.append({"name":str(per_cancer_per_protein_per_drug.iloc[0,-4]),"value":0})
                else:
                    print(per_cancer_per_protein_per_drug)
                per_cancer_per_protein_list.append({"name":name, "value":value, "children": indication_list})
            per_cancer_list.append({"name":protein, "children":per_cancer_per_protein_list})
        overall_list.append({"name":cancer, "children":per_cancer_list})
    overall_dict={"name":"Cancer","children":overall_list}
    return(overall_dict)
	
def disease_protein_drugs_instruction_json(df):
    '''
    Return a json file for circle plots
    Input:
    - Dataframe
    Output:
    - Dictionary
    '''
    overall_list=[]
    for cancer in list(set(df["Cancer"])):
        per_cancer = df[df["Cancer"]==cancer]
        per_cancer_list=[]
        for protein in list(set(per_cancer["Protein"])):
            per_cancer_per_protein = per_cancer[per_cancer["Protein"]==protein]
            per_cancer_per_protein_list=[]
            for drug in list(set(per_cancer_per_protein["MolecularName"])):
                name=""
                value=""
                per_cancer_per_protein_per_drug = per_cancer_per_protein[per_cancer_per_protein["MolecularName"]==drug]
                if per_cancer_per_protein_per_drug.shape[0]==1:
                    #drug present in mutiple drug database
                    name=drug
                    value=str(per_cancer_per_protein_per_drug.iloc[0,3])
                    indication_list=[]
                    if str(per_cancer_per_protein_per_drug.iloc[0,-5])!=str(np.nan):
                        indication_list.append({"name":str(per_cancer_per_protein_per_drug.iloc[0,-5]),"value":1})
                    if str(per_cancer_per_protein_per_drug.iloc[0,-4])!=str(np.nan):
                        indication_list.append({"name":str(per_cancer_per_protein_per_drug.iloc[0,-4]),"value":0})
                else:
                    print(per_cancer_per_protein_per_drug)
                per_cancer_per_protein_list.append({"name":name, "value":value, "children": indication_list})
            per_cancer_list.append({"name":protein, "children":per_cancer_per_protein_list})
        overall_list.append({"name":cancer, "children":per_cancer_list})
    overall_dict={"name":"Cancer","children":overall_list}
    return(overall_dict)


### Generate json file for figure 4
wk="/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/"
protein_drug_pairs=pd.read_excel(wk+"protein_supplementary_tables_20240528.xlsx",
                                 sheet_name="S10",header=1).dropna(subset=["Cancer","Protein","MolecularName"])

figure4_json_dict = cancer_protein_drugs_json(protein_drug_pairs)

# File path where the JSON will be saved
file_path = wk+'figure4_20240529.json'

# Write the dictionary to a JSON file
with open(file_path, 'w') as json_file:
    json.dump(figure4_json_dict, json_file, indent=4) 
	
### Generate json file for figure 5
wk="/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/"
protein_drug_pairs=pd.read_excel(wk+"S11_20230529_CancerDrug_Fig5_S3.xlsx",
                                 sheet_name="Sheet1",header=1).dropna(subset=["Cancer","Protein","MolecularName"])

protein_drug_pairs_treatcancer = protein_drug_pairs[protein_drug_pairs["DailyMed or ATC or Clinical Trials For Cancer"]==True]
figure5_json_dict = cancer_protein_drugs_instruction_json(protein_drug_pairs_treatcancer)
# File path where the JSON will be saved
file_path = wk+'figure5_20240529.json'
# Write the dictionary to a JSON file
with open(file_path, 'w') as json_file:
    json.dump(figure5_json_dict, json_file, indent=4) 


### Generate json file for figure S3
protein_drug_pairs_treatothers = protein_drug_pairs[protein_drug_pairs["DailyMed or ATC or Clinical Trials For Cancer"]==False]    
figureS3_json_dict = disease_protein_drugs_instruction_json(protein_drug_pairs_treatothers)
# File path where the JSON will be saved
file_path = wk+'figureS3_20240529.json'
# Write the dictionary to a JSON file
with open(file_path, 'w') as json_file:
    json.dump(figureS3_json_dict, json_file, indent=4) 