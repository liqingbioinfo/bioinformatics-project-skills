# From entry-level to proficiency

## Install packages (R)
1. install.packages()

2. source("http://bioconductor.org/biocLite.R"); BiocInstaller::biocLite('ggbio');
BiocManager::install(c("GenomicFeatures", "AnnotationDbi"))

3. packageurl <- "http://cran.r-project.org/src/contrib/Archive/ggplot2/ggplot2_0.9.1.tar.gz";
install.packages(packageurl, repos=NULL, type="source")

4. sudo R CMD INSTALL package.tar.gz
conda activate MR [conda install -c conda-forge r-base=4.1.0]
conda install -c conda-forge r-gmp
conda install -c conda-forge r-nloptr
install.packages("arrangements")
install.packages("lme4")
install.packages("iterpc")
install.packages("meta")
install.packages("MendelianRandomization")
remotes::install_github("MRCIEU/TwoSampleMR") [Require R>4.0.0]

## Function
args = commandArgs(trailingOnly=TRUE) # Take inputs as args
tsname= args[1]#for non tissue specific

funcname = function(variable){
	if(){}
	else if(){}
	else{}
	for(i in 1:100){}
	return(variable)
	while(){}
}


## Dataframe

1. ss.protein<- ss.protein[complete.cases(ss.protein$SNP), ]
2. ss.protein<- ss.protein[!duplicated(ss.protein$SNP), ]

### Create a dataframe
```df <- data.frame(Date=as.Date(character()),File=character(), User=character(), stringsAsFactors=FALSE)
stash <- matrix(integer(0), nrow = 0, ncol = 8) %>% as.data.frame()
names(stash) <- c(
   "b_std", "se_std", "p_std", "nsnp_std", "ivs_std", "ivs_used", "focus", "protein")
```
### Add lines/columns to matrix
```
stash[nrow(stash)+1,]=c(stdMR, std_ivs, used_ivs, focus, protein) #Add only one line
cbind(stash, new_matrix)
rbind(stash, stash2)
```
### Delete one line or one column
*Better select than delete*
stash[,-c("A","B","C")]

### filter()
library(dplyr)
filter automatically remove NA, use *filter(df, is.na(x))* to keep NA
Remove NA
```
df_clean = df %>% filter_all(all_vars(!is.na(.)))
df_clean = df %>% filter(!is.na(A) & !is.na(B))
```

```
eqtls = eqtls[eqtls$minor_freq<1, ]
eqtls = eqtls[eqtls$minor_freq>=0.01, ]
eqtls = eqtls[eqtls$P_nonzeros<0.5, ]
eqtls = eqtls[177:309,]

snp.common = intersect(ss.phenotype$SNP, ss.protein.temp$SNP) %>% intersect(., reference.bim$V2)
ss.protein.temp   <- ss.protein.temp[snp.common,] #require SNP as rownames
ss.phenotype.temp <- ss.phenotype[snp.common,] #require SNP as rownames

```
OR
```
eqtls_commonMAF = filter(eqtls, minor_freq<1 & minor_freq>=0.01)
filter(eqtls, tag %in% c(GTEx, PMC20000))
filter(eqtls, SNP %in% snp.common)
filter(flights, between(month, 7, 9)) #between(left, right): left <= x & x <= right
```
### arrange()
library(dplyr)
```
eqtls[order(eqtls$CHR, decreasing=T),], #limited to one variable
```
OR
```
arrange(eqtls, CHR, POS), #desc() from the largest to the smallest
```
### select() [create subset]
library(dplyr)
```
select(eqtls, beta, se, pvalue)
select(eqtls, beta:pvalue), #select all columns between beta and pvalue, including both columns
select(eqtls, -(beta:pvalue)), #remove all columns between beta and pvalue, including both columns

common_genes = intersect(as.character(colnames(expr_data_raw)),as.character(colnames(xae4exp_input)))
common_genes_pheno = c(common_genes,"phen")
expr_data = expr_data_raw %>% select(all_of(common_genes_pheno))
```
starts_with("abc")匹配以“abc”开头的名字
ends_with("xyz")匹配以“xyz”结尾的名字
contains("ijk")匹配包含“ijk”的名字
matches("(.)\\1")选择符合正则表达式的变量。这里是任意包含有重复字符的变量
num_range("x", 1:3)匹配x1，x2，x3
one_of(c("mpg","cyl","garbage"))模糊匹配列名字

```
select(flights, time_hour, air_time, everything()),
#move time_hour, air_time to the left side while keep other columns(everything()) at the right side
```
### rename()
```
rename(eqtls, pVALUE = pvalue)
names(df)[names(df) == "pVALUE"] <- "pvalue"
colnames(df) <- paste0(colnames(df), "_suffix")
```
### mutate()
library(dplyr)
```
# Create the new column with the desired values
df <- df %>%
  rowwise() %>%
  mutate(CRC_Mean = ifelse(is.na(CRC_EUR), CRC_GTEX,
                    ifelse(is.na(CRC_GTEX), CRC_EUR,
                           mean(c(CRC_EUR, CRC_GTEX)))))
```
```
eqtls = eqtls[complete.cases(eqtls), ]
eqtls <- eqtls %>% mutate(minor_freq = ifelse(Freq<=0.5, Freq, 1-Freq))
eqtls <- eqtls %>% mutate(P_nonzeros = ifelse(p==0, 1E-300, p))
```
OR
```
metadata$sample <- NA
metadata$sample[which(str_detect(metadata$cells, "^ctrl_"))] <- "ctrl"
metadata$sample[which(str_detect(metadata$cells, "^stim_"))] <- "stim"
```
### summarize()
library(dplyr)
```
by_group_novel <- group_by(flights, tag, reported)
summarize(by_group_novel, beta = mean(beta, na.rm = TRUE))
```

### Tips
- split one column to multiple
eqtl.pos = unlist(lapply(as.character(eqtl$V2),FUN = function(x){strsplit(x,split = "_")[[1]][2]}))

- join multiple columns to be one col
df$x <- paste(df$n, "-", df$s)

- merge
genes_df = data.frame("Genes"=genes)
merge(employees, address, by="ID", all.y = TRUE) #default="inner join"; outer join: all = TRUE


- gsub
vcfhead <- gsub("WG\\d+-\\S+-(CNUHHCRC_\\d+)@\\d+","\\1",vcfhead, perl=TRUE)
vcfhead <- gsub('CNUHH-CRC-(\\d+)_QC-3158-Cai_\\S+','CNUHHCRC_\\1',vcfhead, perl=T)
vcfhead <- gsub('FMMU-(CC\\d+N)_QC-3158-Cai_\\S+','FMMU_\\1',vcfhead, perl =T)
vcfhead <- gsub('(HCES2-\\d+)_QC-3158-Cai_\\S+','\\1', vcfhead, perl=T)

geneid <- str_extract(gene_df1[,9], "ENSG\\d+.\\d+")
genename <- gsub("gene_name (\\S+);","\\1",str_extract(gene_df1[,9], "gene_name (\\S+);"), perl=T)
gene_used <- as.data.frame(cbind(geneid,genename,gene_df1[,c(1,4,5,3)]))

metadata$sample <- NA
metadata$sample[which(str_detect(metadata$cells, "^ctrl_"))] <- "ctrl"
metadata$sample[which(str_detect(metadata$cells, "^stim_"))] <- "stim"

### RDS
- Save an object to a file
```
saveRDS(object, file = "my_data.rds")
```
- Restore the object
```
readRDS(file = "my_data.rds")
```

## Reference:
1. https://www.geeksforgeeks.org/dataframe-operations-in-r/
2. https://shixiangwang.github.io/home/cn/post/2019-11-06-data-processing-with-dplyr/
3. https://www.dataquest.io/blog/apply-functions-in-r-sapply-lapply-tapply/
