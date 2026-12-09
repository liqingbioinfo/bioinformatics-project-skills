import pandas as pd

CellTypes=["HCT", "SW"]
Genes=["BORA", "CEP89", "NIN", "PTK9L", "RAD21"]

wk="/data/sbcs/GuoLab/backup/RNA-seq/13713-XG/processed/rnaseqc_out"
meta_df=pd.read_excel("/data/sbcs/GuoLab/backup/RNA-seq/13713-XG/data/13713-XG_project_summary.xlsx", sheet_name="Sheet1")
rna_seq_de_res=pd.DataFrame()

#prepare NT expression 
def load_ct_NT(ct, meta_df):
    NT_samples_names=list(meta_df[meta_df["Description"].str.contains(ct+"_NT")]["Sample Name"])
    ct_NT=pd.read_csv("/data/sbcs/GuoLab/backup/RNA-seq/13713-XG/processed/rnaseqc_out/"+NT_samples_names[0]+".gene_tpm.gct", sep="\t", header=2)
    for sample in NT_samples_names[1:]:
        ct_NT_persample = pd.read_csv("/data/sbcs/GuoLab/backup/RNA-seq/13713-XG/processed/rnaseqc_out/"+sample+".gene_tpm.gct", sep="\t", header=2)
        ct_NT = pd.merge(ct_NT, ct_NT_persample[["Name", sample]], on="Name", how="inner")
    return ct_NT
        
        
x = load_ct_NT("HCT", meta_df)        
for ct in CellTypes:
    ct_NT_prefix=load_ct_NT(ct, meta_df)
    for gene in Genes:
        ct_NT_KD = ct_NT_prefix
        KD_samples_names=list(meta_df[meta_df["Description"].str.contains(ct+"_"+gene)]["Sample Name"])
        for sample in KD_samples_names:
            ct_KD_persample = pd.read_csv("/data/sbcs/GuoLab/backup/RNA-seq/13713-XG/processed/rnaseqc_out/"+sample+".gene_tpm.gct", sep="\t", header=2)
            ct_NT_KD = pd.merge(ct_NT_KD, ct_KD_persample[["Name", sample]], on="Name", how="inner")
        #A common practice is to filter out genes with a sum of TPMs across all samples below a certain threshold
        ct_NT_KD_tpm1 = ct_NT_KD[ct_NT_KD.iloc[:, 2:].sum(axis=1) >= 1]
        print(ct_NT_KD_tpm1.shape)
        ct_NT_KD_tpm1.rename(columns={"Name":"NAME","Description":"DESCRIPTION"}, inplace=True)
        ct_NT_KD_tpm1["NAME"]=ct_NT_KD_tpm1["NAME"].str.split(".").str[0]
        ct_NT_KD_tpm1=ct_NT_KD_tpm1.drop(columns=["NAME"])
        ct_NT_KD_tpm1.to_csv("/data/sbcs/GuoLab/backup/liq17/MethExp/RNA_seq_DE/GSEA/"+ct+"_NT_"+gene+".tpm.txt", sep="\t", index=False)
        with open("/data/sbcs/GuoLab/backup/liq17/MethExp/RNA_seq_DE/GSEA/"+ct+"_NT_"+gene+".cls", "w") as fw:
            fw.write(" ".join(["6","2","1"])+"\n")
            fw.write(" ".join(["# NT",gene])+"\n")
            fw.write(" ".join(["0","0","0","1","1","1"])+"\n")