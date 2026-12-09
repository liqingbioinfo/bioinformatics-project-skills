import tqdm
import scipy.stats as stats
import pandas
import numpy
import xlrd

### Load in signature logDiffExpr or Z scores

target_tissues=['breast','large_intestine','lung','ovary','pancreas','prostate']
tissue_index=0
target_tissue = target_tissues[tissue_index]
all_zscores_df=pd.read_csv("/ProteinsDrugs/iLINCS/LIB5_signature_expr_logDiffExpr_"+target_tissue+".csv")
all_zscores_df.rename(columns={"Name_GeneSymbol":"Gene name"},inplace=True)

### Load in TWAS Z scores
cancer="BRCA" #BRCA, LUNG, COADREAD, OV, PAAD, PRAD
tg_zscores=pd.read_excel("/ProteinsDrugs/Manuscripts_Tables_Figures/TWAS_Z_sources.xlsx",sheet_name=cancer, header=1)


TWAS_all_zscores = pd.merge(tg_zscores[["Gene name","Z score"]], all_zscores_df, on="Gene name", how="inner")


### Select 50 most up- and downregulated genes based on signatures logDiffExp or Z scores 
### Conduct pearson correlation between 100 genes signatures logDiffExp or Z scores and TWAS Z scores

tg_drug_corr=pd.DataFrame()
cp_cols_list=list(range(2,TWAS_all_zscores.shape[1],2))
for i in tqdm.tqdm(cp_cols_list):
    tmp=TWAS_all_zscores.iloc[:,[1,i,i+1]]
    col2=list(tmp.columns)[1] #logDiffEx
    col3=list(tmp.columns)[2] #logDiffEx P
    
    tmp_up=tmp[tmp[col2]>0]
    tmp_up_sort=tmp_up.sort_values(by=col2,ascending=False).head(50)
    tmp_down=tmp[tmp[col2]<0]
    tmp_down_sort=tmp_down.sort_values(by=col2,ascending=True).head(50)
    P100 = pd.concat([tmp_up_sort,tmp_down_sort],axis=0)
    P100.reset_index(inplace=True)
    cor = scipy.stats.pearsonr(P100.iloc[:,1],P100.iloc[:,2])
    spr = scipy.stats.spearmanr(P100.iloc[:,1],P100.iloc[:,2])
    tg_drug_corr=pd.concat([tg_drug_corr, pd.DataFrame({"sig_id":[col2],"CorrPear_sta":[cor[0]],"CorrPear_p":[cor[1]], "CorrSpear_sta":[spr[0]],"CorrSpear_p":[spr[1]]})])
	
tg_drug_corr["Cancer"]=[cancer]*tg_drug_corr.shape[0]
tg_drug_corr.to_csv("/ProteinsDrugs/Manuscripts_Tables_Figures/LIB5_twas_"+cancer+"_"+target_tissue+"_zscores_corr.csv",index=False)