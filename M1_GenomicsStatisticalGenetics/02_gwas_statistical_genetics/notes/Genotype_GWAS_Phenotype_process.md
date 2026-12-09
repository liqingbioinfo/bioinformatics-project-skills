# Genotype data process

## dbGaP

### Genotype
1. vcf to bed/bim/fam
```
/nobackup/sbcs/liq17/biosoft/plink --vcf "$vcfs" --keep "$sample" --make-bed --keep-allele-order --out "$output"
```
VCF[REF: A2     ALT: A1] [.vcf (1000 Genomes Project text Variant Call Format)]
--keep-allele-order forces the original A1/A2 allele encoding to be preserved
Output BIM format: 
-Chromosome code (either an integer, or 'X'/'Y'/'XY'/'MT'; '0' indicates unknown) or name
-Variant identifier
-Position in morgans or centimorgans (safe to use dummy value of '0')
-Base-pair coordinate (1-based; limited to 231-2)
-Allele 1 (corresponding to clear bits in .bed; usually minor)
-Allele 2 (corresponding to set bits in .bed; usually major)

2. calculate maf
```
/nobackup/sbcs/liq17/biosoft/plink --bfile xx --freq --keep-allele-order --out xx.freq
```

3. Extract SNP subsets based on list of ExpressionDirectedSNPsWeights_b38
```
plink --bfile data --extract mysnps.txt
```

4. Quickly get SNP (chr, pos) information
```
awk -F "," 'BEGIN{OFS=","}{print $1,$2}' dbGaP_NFBC66_r10_1.csv > dbGaP_NFBC66_r10_1_chr_pos.csv
```

5. Liftover to change SNP coordinates
```
from pyliftover import LiftOver
lo=LiftOver('hg38','hg19')  #'hg19', 'hg38'
hg19_pos_list=[]

for row_index in range(whole_blood_weights.shape[0]):
    chr_ = whole_blood_weights.iloc[row_index, 1]
    hg38_pos = whole_blood_weights.iloc[row_index, 0]
    new = lo.convert_coordinate("chr"+str(chr_), int(hg38_pos))
    if new is not None and (len(new)>0):
        hg19_pos = str(int(new[0][1]))
        hg19_pos_list.append(hg19_pos)
    else:
        print("Cannot convert from hg38 to hg19 "+str(chr_)+" "+str(hg38_pos))
        hg19_pos_list.append(str(np.nan))
```

6. Gene name, symbol, ENSG
```
#python
def get_gene_annotation(gene_annot_file_name):
    # Read the gene annotation file
    gene_df = pd.read_csv(gene_annot_file_name, header=None, sep="\t", dtype=str, engine='python', comment="#")
    # Filter for rows where the third column equals "gene"
    gene_df1 = gene_df[gene_df[2] == "gene"]
    # Extract the gene_id (ENSG) and gene_name using regular expressions
    geneid = gene_df1[8].apply(lambda x: re.search(r"ENSG\d+\.\d+", x).group() if re.search(r"ENSG\d+\.\d+", x) else None)
    genename = gene_df1[8].apply(lambda x: re.search(r"gene_name (\S+);", x).group(1) if re.search(r"gene_name (\S+);", x) else None)
    # Create the final dataframe with the required columns
    gene_used = pd.DataFrame({
        "geneid": geneid,
        "genename": genename,
        "chr": gene_df1[0],
        "start": gene_df1[3],
        "end": gene_df1[4],
        "anno": gene_df1[2],
        "direction": gene_df1[6]})
    # Filter for the specified chromosome
    return gene_used
gtf_df=get_gene_annotation("/nobackup/sbcs/liq17/ref/gencode/gencode.v19.annotation.gtf")
```
```
#R
get_gene_annotation <- function(gene_annot_file, chrom, bp, flank){
    gene_df <- read.table(gene_annot_file,header=F,stringsAsFactors =F,sep="\t",fill=T)
    gene_df1 <- filter(gene_df,V3 %in% "gene")
    geneid <- str_extract(gene_df1[,9], "ENSG\\d+.\\d+")
    genename <- gsub("gene_name (\\S+);","\\1",str_extract(gene_df1[,9], "gene_name (\\S+);"), perl=T)
    gene_used <- as.data.frame(cbind(geneid,genename,gene_df1[,c(1,4,5,3)]))
    colnames(gene_used) <- c("geneid","genename","chr","start","end","anno")
    gtf_used <- filter(gene_used, gene_used[,3] %in% ('chr' %&% chrom))
	variant_flank_start=max(as.numeric(bp)-flank, 0 )
	variant_flank_end=as.numeric(bp)+flank
	gtf_used2 <- filter(gtf_used, 
					   ((gtf_used[,4] > variant_flank_start) & (gtf_used[,4] < variant_flank_end)) | 
					   ((gtf_used[,5] > variant_flank_start) & (gtf_used[,5] < variant_flank_end)))
    gtf_used2
}

get_transcript_annotation <- function(gene_annot_file, chrom, bp, flank){
    gene_df <- read.table(gene_annot_file,header=F,stringsAsFactors =F,sep="\t",fill=T)
    gene_df1 <- filter(gene_df,V3 %in% "transcript")
    geneid <- str_extract(gene_df1[,9], "ENST\\d+.\\d+")
    genename <- gsub("gene_name (\\S+);","\\1",str_extract(gene_df1[,9], "gene_name (\\S+);"), perl=T)
    gene_used <- as.data.frame(cbind(geneid, genename,gene_df1[,c(1,4,5,3)]))
    colnames(gene_used) <- c("geneid","genename","chr","start","end","anno")
    gtf_used <- filter(gene_used, gene_used[,3] %in% ('chr' %&% chrom))
	variant_flank_start=max(as.numeric(bp)-flank, 0 )
	variant_flank_end=as.numeric(bp)+flank
	gtf_used2 <- filter(gtf_used, 
					   ((gtf_used[,4] > variant_flank_start) & (gtf_used[,4] < variant_flank_end)) | 
					   ((gtf_used[,5] > variant_flank_start) & (gtf_used[,5] < variant_flank_end)))
    gtf_used2
}
```

7. chr/pos to rs
#### ANNOVA full process
```
variants_df=pd.read_csv("")
variants_df=variants_df.drop_duplicates(subset=["ID"])
varids_extend_df=variants_df["ID"].str.split("_",expand=True)
varids_extend_df.columns=["CHR","POS","A2","A1","BUILD"]
varids_extend_df["END"]=varids_extend_df["POS"]
varids_extend_df[["CHR","POS","END","A2","A1"]].to_csv(wk+"/"+out_prefix+".forAnnova.txt",sep="\t",index=False,header=False)

wk="/nobackup/sbcs/chenz27/CRC_TF/twas/UVA/genotype/plink2/"
for chrom in range(1,23):
    b_s=pd.read_csv(wk+"chr"+str(chrom)+".dose.filter.R03.pvar", sep="\t")
    for_annovar(b_s, wk, str(chrom))
	
print("/nobackup/sbcs/liq17/biosoft/annovar/annotate_variation.pl "+str(chrom)+".forAnnova.txt /nobackup/sbcs/liq17/biosoft/annovar/humandb/ -filter -build hg38 -dbtype avsnp151")

for chrom in range(1,23):
    wk="/nobackup/sbcs/chenz27/CRC_TF/twas/UVA/genotype/plink2/"
    pvar=pd.read_csv(wk+"chr"+str(chrom)+".dose.filter.R03.pvar", sep="\t")
    dropped_file=pd.read_csv(wk+str(chrom)+".forAnnova.txt.hg38_avsnp151_dropped", sep="\t", header=None)
    dropped_file.columns=["avsnp","SNP","chr","start","end","REF","ALT"]
    dropped_file=dropped_file.sort_values(by=["chr","start"])
    dropped_file["start"]=dropped_file["start"].astype("str")
    dropped_file["ID"]=dropped_file[["chr","start","REF","ALT"]].agg("_".join, axis=1)
    dropped_file["ID"]=dropped_file["ID"]+"_b38"
    pvar_dropped = pd.merge(pvar, dropped_file[["ID","SNP"]], on="ID", how="left")
    print(pvar_dropped[pvar_dropped["SNP"].isna()].shape)
    pvar_dropped_out=pvar_dropped[["#CHROM","POS","SNP","REF","ALT"]] ##CHROM	POS	ID	REF	ALT
    pvar_dropped_out.rename(columns={"SNP":"ID"},inplace=True)
    pvar_dropped_out.to_csv("/nobackup/sbcs/chenz27/CRC_TF/twas/UVA/genotype/plink2/rsformat/chr"+str(chrom)+".dose.filter.R03.pvar", na_rep=".", sep="\t", index=False)
```
##### ANNOVA databases
https://annovar.openbioinformatics.org/en/latest/user-guide/download/
Here is the link to download ANNOVAR: http://www.openbioinformatics.org/annovar/download/0wgxR2rIVP/annovar.latest.tar.gz

- 首先下载注释用数据库：[https://annovar.openbioinformatics.org/en/latest/user-guide/download/]
cd /work/long_lab/qli/biosoft/annovar
./annotate_variation.pl -downdb -webfrom annovar -buildver hg19 avsnp150 humandb/
./annotate_variation.pl -downdb -webfrom annovar -buildver hg38 avsnp151 humandb/
./annotate_variation.pl -downdb -webfrom annovar -buildver hg38 1000g2015aug humandb/  [1000G is not good for rs number, use avsnp151]

- chr pos --> rs 完成后即可进行转换[https://annovar.openbioinformatics.org/en/latest/user-guide/input/]
awk 'BEGIN {OFS="\t"} {print $1, $4, $4, $6, $5}' ALL.chr1_shapeit2_snvindels_v2a_27022019.GRCh38.phased_EAS.bim > chr1.avinput
/work/long_lab/qli/biosoft/annovar/annotate_variation.pl 1.anno.txt /work/long_lab/qli/biosoft/annovar/humandb/ -filter -build hg38 -dbtype avsnp150

/nobackup/sbcs/liq17/biosoft/annovar/annotate_variation.pl chr1.avinput /nobackup/sbcs/liq17/biosoft/annovar/humandb/ -filter -build hg38 -dbtype avsnp151
[variants in hg38_avsnp151_filtered usually have maf < 0.001]
/nobackup/sbcs/liq17/biosoft/annovar/annotate_variation.pl chr1.avinput /nobackup/sbcs/liq17/biosoft/annovar/humandb/ -filter -build hg38 -dbtype 1000g2015aug_all
[1000G is not as good as avsnp151 for rs number]

head T1D.txt, Chromosome ("chr" prefix is optional), Start, End, Reference Allele, Alternative Allele
chr2 186229004 186229004 C T
chr7 6026775 6026775 T C
### 如果missing的rs太多，把没有rs的variants 的alleles位置换一个

### rs --> chr,pos,maf [1000G]


### GWAS summary statistics
GWAS SS[https://huwenboshi.github.io/data%20management/2017/11/23/tips-for-formatting-gwas-summary-stats.html]
![My Image](./Figures/Zscores.png)
![My Image](./Figures/Z_2_Beta_SE.png)
from scipy.stats import norm
phe562["BETA"]=np.log(phe562["or"])
phe562["Z"] = scipy.stats.norm.ppf(phe562["pval"]/2, loc=0, scale=1)
phe562["SE"]=np.abs(np.log(phe562["or"])/phe562["Z"])

[https://www.cnblogs.com/chenwenyan/p/14481976.html]
```
1. se 计算
1.1 有 beta、p ，计算se；
se=sqrt(((beta)^2)/qchisq(p,1,lower.tail=F))
1.2 有 or、p ，计算se；
se=abs(log(or)/qnorm(p/2))
1.3 有 freq、zscore、N ，计算se；
se <- 1/sqrt((2*freq)*(1-(freq))*(N+(zscore^2)))
2. beta 计算
2.1 有 freq、zscore、N ，计算beta；
beta <- zscore*(1/sqrt((2*freq)*(1-(freq))*(N+(zscore^2))))
3. zscore计算
3.1 有 beta、p ，计算zscore；
c=-qnorm(p/2)
情况1：beta > 0，zscore = c
情况2：beta < 0，zscore = -c
3.2 有 or、p ，计算zscore；
c=qnorm(1-p/2)
情况1：or > 1，zscore = c
情况2：or < 1，zscore = -c
3.3 有 beta、se ，计算zscore；
zscore=beta/se
3.4 有 or、se ，计算zscore；
zscore=log(or)/se
注意：这里的se指的是log(or)的se，plink给出的se就是默认log(or)的se
4. beta 和 OR 的转换
4.1 beta to OR:
Beta = log(OR)
4.2 OR to beta:
OR = exp(beta)

5. Calculate lambda
(1) Convert your output to chi-squared values
# For z-scores, just square them
chisq <- data$z^2
# For chi-squared values, keep as is
chisq <- data$chisq
# For p-values, calculate chi-squared statistic
chisq <- qchisq(1-data$pval,1)
(2) Calculate lambda gc (λgc)
median(chisq)/qchisq(0.5,1)
```

0. Imputation of GWAS SS based on 1000G European
- Make SS file: assoc_res[["SNP", "CHR", "BP", "A1", "A2", "N","BETA","SE", "P"]].to_csv(root+dis+".sumstats.gz", compression="gzip", sep="\t",index=False)
- Run fizi: https://github.com/bogdanlab/fizi/tree/master?tab=readme-ov-file

1. Create SNP short IDs
```
targets= thca_critical_sorted[['chr', 'pos']].agg('_'.join, axis=1)
```

2. FDR correct pvalues
```
NFBC_bim_df_dropnan = NFBC_bim_df.dropna()

from statsmodels.stats.multitest import fdrcorrection
eQTL_df['fdr']=list(fdrcorrection(np.array(eQTL_df["pval_nominal"]), alpha=0.05, method='indep')[1])
```

3. pvalue to t test statistics/ Z scores [https://huwenboshi.github.io/data%20management/2017/11/23/tips-for-formatting-gwas-summary-stats.html]
```
import numpy as np
from scipy.stats import t
# Set the degrees of freedom and alpha level (significance level)
df = 35369
alpha = 0.05
# Calculate the t-value from the p-value
p_value = 4.05723134129731e-05
t_value = t.ppf(1 - p_value/2, df)
print(t_value)
```

4. change beta signs and freq
[The effect allele is the allele to which the effect estimate refers](https://academic.oup.com/ije/article/49/5/1734/5900777)
```
#python
gwas_df_protein["freq"]=gwas_df_protein["freq"].astype("float")
gwas_df_protein["b"]=gwas_df_protein["b"].astype("float")
gwas_df_protein["b"] = list(np.where(gwas_df_protein["freq"]>0.5, -gwas_df_protein["b"], gwas_df_protein["b"]))
gwas_df_protein["minor_allele_freq"]=list(np.where(gwas_df_protein["freq"]>0.5, 1-gwas_df_protein["freq"], gwas_df_protein["freq"]))

#R, add one minor allele frequency to gwas summary statistics
library(dplyr)
gwas <- gwas %>% mutate(minor_freq = ifelse(A1FREQ<=0.5, A1FREQ, 1-A1FREQ))

gwas_common_snps <- gwas %>% filter(minor_freq > 0.01) OR gwas = gwas[gwas$A1FREQ>=0.05, ]
```

5. Impute or add rs number / Impute or add frequency based on reference datasets
code: GWAS_map2_dbSNP.py
ref:
* [hg19_frequency_population, dbSNP build 155 release notes](https://ftp.ncbi.nih.gov/snp/latest_release/)
* [European population_frequency](https://ftp.ncbi.nih.gov/snp/population_frequency/latest_release/)
 Name    Size    Description
 ALFA:SAMN10492695       -       European
 ALFA:SAMN10492696       -       African Others
 ALFA:SAMN10492697       -       East Asian
 ALFA:SAMN10492698       -       African American
 ALFA:SAMN10492699       -       Latin American 1
 ALFA:SAMN10492700       -       Latin American 2
 ALFA:SAMN10492701       -       Other Asian
 ALFA:SAMN10492702       -       South Asian
 ALFA:SAMN10492703       -       African
 ALFA:SAMN10492704       -       Asian
 ALFA:SAMN10492705       -       Total
 ALFA:SAMN11605645       -       Other
* [ucsc snp151 hg38](https://genome.ucsc.edu/cgi-bin/hgTables?hgta_doMainPage=1&hgta_group=varRep&hgta_track=snp151&hgta_table=snp151&hgsid=1577827139_Gpeuegspno4AySk9EfSaAXTAcEtD)
ftp://hgdownload.cse.ucsc.edu/goldenPath/hg38/database/snp151.txt.gz

6. Plink (2.0)
seq 1 22 | parallel "/home/ec2-user/project/biosoft/plink2 --pfile  ../MEGA4_chr{} --glm no-firth hide-covar omit-ref --pheno MEGA4_pheno_set1.txt --pheno-col-nums 10 --covar MEGA4_pheno_set1.txt --covar-name Sex,Age,PC1,PC2,PC3,PC4,PC5 --covar-variance-standardize --min-af 0.01 --out set1_chr{}"

./biosoft/annovar/annotate_variation.pl set2_Pheno.4annova.txt ./biosoft/annovar/humandb/ -filter -build hg19 -dbtype avsnp150

./biosoft/ldsc/ldsc.py --h2 set1_Pheno.ldsc.txt --ref-ld-chr ./AlkesPriceGroup/eur_w_ld_chr/ --out set1_Pheno.ldsc --w-ld-chr ./AlkesPriceGroup/eur_w_ld_chr/

Plink 1.19
- Simple linear regression (marginal effects), plink[https://zzz.bwh.harvard.edu/plink/anal.shtml]
```
plink --bfile xxx --assoc
```

- Linear mixed models
```
java –Xmx2g –jar jawamix5.jar import -ig Example.num.csv -o Example.hdf5

java –Xmx2g –jar jawamix5.jar kinship -ig Example.hdf5 -o ExampleRRM -m RRM
java –Xmx2g –jar jawamix5.jar emmax -ig Example.hdf5 -ip ExamplePheno.tsv -o ExampleEmmaxRes -ik ExampleRRM

java –Xmx2g –jar jawamix5.jar kinshipwe -ig Example.hdf5 -o ExampleRRMwe -wg ExpressionDirectedSNPsWeights_b38.txt -m RRM
java –Xmx2g –jar jawamix5.jar emmax -ig Example.hdf5 -ip ExamplePheno.tsv -o ExampleEDLMMRes -ik ExampleRRMwe
```

- Summary statistics
```
/work/long_lab/qli/biosoft/plink --bfile $1 --pca --out $1
/work/long_lab/qli/biosoft/plink -bfile $1 --allow-no-sex --covar $1.eigenvec --out $1_beta --logistic beta --ci 0.95 --adjust
```

7. EMMAx
http://genetics.cs.ucla.edu/emmax/install.html
Commands:
    plink --bfile [bed_prefix] (or --file [ped_prefix]) --recode12 --output-missing-genotype 0 --transpose --out [tped_prefix]
        --recode12: The '12' modifier causes A1 (usually minor) alleles to be coded as '1' and A2 alleles to be coded as '2'.  (https://www.cog-genomics.org/plink/1.9/data)

    phenotype file :
        Three columns: FAMID, INDID, and phenotype values. Missing pheno represents by NA.
        Individuals in the same order as tfam file

    kinship matrix:
        IBS matrix: emmax-kin -v -h -s -d 10 [tped_prefix]
        BN matrix: emmax-kin -v -h -d 10 [tped_prefix] (slower)

    EMMAX with the phenotype, tped/tfam files, and the kinship files as follows:
        emmax -v -d 10 -t [tped_prefix] -p [pheno_file] -k [kin_file] -o [out_prefix]


8. SNPs annotations by machine learning models:
    VEP22 version 95 with the LOFTEE plugin to annotate variants against GRCh38 using hail, including SIFT47 and PolyPhen-2 scores48, according to the GENCODE v19 reference.
    version 2.1.1 gnomAD site annotations49 and MPC scores24 after lifting the genome coordinates over to GRCh38. MPC is an aggregate score that uses ExAC to identify subgenic regions that are depleted of missense variation in combination with existing metrics to create a composite predictor.
    Combined Annotation Dependent Depletion version 1.424,50, and we annotated constraint using the gnomAD loss-of-function metrics table from release 2.1.1 (ref. 49). We then processed the VEP annotated consequences, and we defined variant-specific consequences and gene annotations as the most severe consequence of a canonical transcript on which that variant lies.
    SuSIE: Wang, G., Sarkar, A., Carbonetto, P. & Stephens, M. A simple new approach to variable selection in regression, with application to genetic fine mapping. J. R. Stat. Soc. 82, 1273–1300 (2020).
    SLDP: Reshef, Y. A. et al. Detecting genome-wide directional effects of transcription factor binding on polygenic disease risk. Nat. Genet. 50, 1483–1493 (2018).


### Phenotype
1. txt to tsv
```
#### Merge two dataframes to be one and collect the phenotype infor for subjects
SUBID_SAMPLEID["PRIMARY_DISEASE"] = SUBID_SAMPLEID["PRIMARY_DISEASE"].astype("str")
SCZ_Control = SUBID_SAMPLEID.loc[~SUBID_SAMPLEID["PRIMARY_DISEASE"].str.contains("Bipolar_Disorder")]
SUBID_SAMPLEID_SCZ_Control = pd.merge(SCZ_Control,SAMPLEID[["SUBJID","SAMPID"]], on="SUBJID",how="inner")
SUBID_SAMPLEID_SCZ_Control["Pheno"] = np.where((SUBID_SAMPLEID_SCZ_Control["ANALYSIS_CAT"]=="Case"), "1", "0")
SUBID_SAMPLEID_SCZ_Control[["SAMPID","Pheno"]].to_csv("pheno.tsv",sep="\t",index=False)
```

2. xlsx format for Excel
```
==============read xlsx into df==============
import xlrd
xlsx_file = 'SupplementTables_20221219.xlsx'
df=pd.read_excel(xlsx_file,sheet_name="S2",header=1, engine="openpyxl") OR df = pd.read_excel(xlsx_file, sheet_name=dis_table.get(dis), engine="openpyxl")

==============write df to xlsx==============
writer =  pd.ExcelWriter('Supplementary_tables.xlsx',engine='xlsxwriter')
s1.to_excel(writer,  sheet_name='S1', na_rep="null",index=False)
writer.close()
```

3. Quickly check individuals in each phenotype group
```
awk -F "\t" '{a[$2]++}END{for (x in a) {print x,a[x]}}' pheno.tsv

for i in {2..10}; do awk -F "\t" 'BEGIN{OFS="\t"}{print $1,$"'${i}'"}' sim_pheno.all.pheno > ./skat_pheno2/${i}.pheno; done
```
