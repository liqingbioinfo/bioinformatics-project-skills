root="/data/sbcs/GuoLab/backup/liq17/" #/work/long_lab/qli/postdoc/
chembl=pd.read_excel(root+"Drugs_Proteins/Proteins_Drugs_20250321.xlsx",sheet_name="ChEMBL")
ttd=pd.read_excel(root+"Drugs_Proteins/Proteins_Drugs_20250321.xlsx",sheet_name="TTD")
drugbank=pd.read_excel(root+"Drugs_Proteins/Proteins_Drugs_20250321.xlsx",sheet_name="DB")
opentarget=pd.read_excel(root+"Drugs_Proteins/Proteins_Drugs_20250321.xlsx",sheet_name="OpenTargets")
chembl_moa=chembl[chembl["MOA_GENE"]==chembl["Genes"]]

a=chembl_moa[chembl_moa["Genes"].isin(twas_genes_set)]
b=ttd[ttd["Genes"].isin(twas_genes_set)]
c=drugbank[drugbank["Genes"].isin(twas_genes_set)]
d=opentarget[opentarget["Genes"].isin(twas_genes_set)]

wk="/data/sbcs/GuoLab/backup/liq17/IBD_MBD/IBD_GWAS_TWAS/ms_figures_tables/drugsres/"
pd.merge(genes_query, a, on="Genes", how="right").to_csv(wk+"1.csv",index=False)
pd.merge(genes_query, b, on="Genes", how="right").to_csv(wk+"2.csv",index=False)
pd.merge(genes_query, c, on="Genes", how="right").to_csv(wk+"3.csv",index=False)
pd.merge(genes_query, d, on="Genes", how="right").to_csv(wk+"4.csv",index=False)

#/panfs/accrepfs.vampire/nobackup/sbcs/liq17/MethExp/Manuscript_Tables_Figures/drugres
output=pd.concat([a,b,c,d])
#keep promising drugs
output["indication_scispacy"] = output["indication_scispacy"].str.replace('^;', '')
output=output[~output["Max Phase"].isna()]
output["Max Phase"]=output["Max Phase"].astype('str')
output["Drug Brand Name"] = output["Drug Brand Name"].str.upper()
output["Max Phase"] = output["Max Phase"].str.upper()

##put the Disease from TTD approved drug to ATC
output["Drug Indications (DailyMed or ATC)"]=np.where( (output["DrugResouces"]=="TTD") & (output["Max Phase"].str.contains("APPROV")),
                                                      output["Disease"],
                                                      output["Drug Indications (DailyMed or ATC)"])
##put the Disease from TTD not approved drug to Clinical trial
output["Drug Indications (ClinicalTrials)"]=np.where( (output["DrugResouces"]=="TTD") & (~output["Max Phase"].str.contains("APPROV")),
                                                      output["Disease"],
                                                      output["Drug Indications (ClinicalTrials)"])

##put the Disease from DrugBank approved drug to ATC
output["Drug Indications (DailyMed or ATC)"]=np.where( (output["DrugResouces"]=="DrugBank") & (output["Max Phase"].str.contains("APPROV")),
                                                      output["indication_scispacy"],
                                                      output["Drug Indications (DailyMed or ATC)"])
##put the Disease from DrugBank not approved drug to Clinical trial
output["Drug Indications (ClinicalTrials)"]=np.where( (output["DrugResouces"]=="DrugBank") & (~output["Max Phase"].str.contains("APPROV")),
                                                      output["indication_scispacy"],
                                                      output["Drug Indications (ClinicalTrials)"])

output=output.drop_duplicates()
withdraw_strings='Investigative|Discontinued in Phase 2|Preclinical|Terminated|Withdrawn from market|Discontinued in Phase 1|Discontinued in Phase 3|experimental|investigational|withdrawn|vet_approved|nutraceutical|nutraceutical|illicit'
output=output[~output["Max Phase"].str.contains(withdraw_strings.upper(), regex=True)]
output.to_csv(wk+"/1234.csv",index=False)
print(output['Genes'].nunique())