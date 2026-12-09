#conda activate twasguo
library("methods")
library("glmnet")
library("stringr")
library("data.table")
library("dplyr")
args <- commandArgs(trailingOnly=T)

###### I. paramter ###### 
tissue="colontrans"  #colontrans, breast, lung, prostate

if(tissue == "colontrans"){
##Colontrans
CTlist=c("ABS","CT","EE","GOB","STM","TAC","TUF")
}else if(tissue == "breast"){
##Breast
CTlist=c("cluster1","cluster3","cluster12","cluster17","cluster35","cluster39")
}else if(tissue == "lung"){
##Lung
CTlist=c("cluster3","cluster5","cluster6","cluster8","cluster9","cluster10","cluster17","cluster39")
}else if(tissue == "prostate"){
##Prostate
CTlist=c("cluster3","cluster4","cluster8","cluster10","cluster12","cluster17","cluster34","cluster39")
}else{
print("Error, tissue not available")
q()
}

CT <- CTlist[as.numeric(args[1])]
chrom <- as.character(args[2])
print(tissue)
print(CT)
print(chrom)
analyse_prefix <- paste0("GTEX_",tissue,"_",CT)

###### II. input files ######
if(tissue == "colontrans"){
##Colontrans
expression_file <-  paste0("/work/long_lab/qli/postdoc/MethExpr/GTEx_SC_Bulk/hires54k_gtex_colontrans_genes10k_SingleCellTPM_BulkTPM/",CT,".10k.tpm.qn.invern.afterpeer.invern.csv") # qn -> inverse -> peer -> inverse
}else if(tissue == "breast"){
##Breast
expression_file <-  paste0("/work/long_lab/qli/postdoc/MethExpr/GTEx_SC_Bulk/hires54k_gtex_breast_genes10k_SingleCellTPM_BulkTPM/",CT,".10k.tpm.qn.invern.afterpeer.invern.csv") # qn -> inverse -> peer -> inverse
}else if(tissue == "lung"){
##Lung
expression_file <-  paste0("/work/long_lab/qli/postdoc/MethExpr/GTEx_SC_Bulk/hires54k_gtex_lung_genes10k_SingleCellTPM_BulkTPM/",CT,".10k.tpm.qn.invern.afterpeer.invern.csv") # qn -> inverse -> peer -> inverse
}else if(tissue == "prostate"){
##Prostate
expression_file <-  paste0("/work/long_lab/qli/postdoc/MethExpr/GTEx_SC_Bulk/hires54k_gtex_prostate_genes10k_SingleCellTPM_BulkTPM/",CT,".10k.tpm.qn.invern.afterpeer.invern.csv") # qn -> inverse -> peer -> inverse
}else{
print("Error, tissue not available")
q()}

snp_annot_file <- paste0("/work/long_lab/qli/postdoc/MethExpr/Genotype_GTEx/genotype_wb/gtexV8_WGS_EUR_blood_genotype_PASS.vcf.chr",chrom,".bim")
genotype_file <- paste0("/work/long_lab/qli/postdoc/MethExpr/Genotype_GTEx/genotype_wb/gtexV8_WGS_EUR_blood_genotype_PASS.vcf.chr",chrom,".gt.gt")
gene_annot_file  <- "/work/long_lab/qli/ref/gencode/gencode.v26.annotation.gene.gtf"

# vcf head
vcfhead <- read.table("/work/long_lab/qli/postdoc/MethExpr/Genotype_GTEx/genotype_wb/vcf.head",header = F, stringsAsFactors = F)
vcfhead <- gsub("(VM\\d+)_\\S+","\\1",vcfhead,perl=T)

###### III. set function  ######
source("/work/long_lab/qli/postdoc/GenoPhenoBasic.R")


###### IV. run analysis ######
# parameter for analysis 
maf=0.05
cis_window=1000000
dir.create("temp2", showWarnings = FALSE)
temp.outdir <- "temp2/"

# 1. Inite analysis
gene_annot <- get_gene_annotation(gene_annot_file, chrom)
snp_annot <- read.table(snp_annot_file, header = F, stringsAsFactors = F)
colnames(snp_annot) <- c("chr","varID","geno","pos","alt","ref")
#snp_annot$varID <- gsub("chr(\\S+)","\\1",snp_annot$varID,perl=TRUE)

# 2. Expression genes check
expr_df <- get_gene_expression(expression_file, gene_annot)
# Expr_df is neither NULL nor EMPTY
if(!is.null(expr_df) & (dim(expr_df)[2]!=0)){
  print(paste0("Number of genes to be analyzed ", as.character(dim(expr_df)[2])))
}else{
  print("Error: No genes remain, exit")
  q()
}

# 3. Organize gentoyep and expression to contain only common subjects
samples<-intersect(vcfhead[6:length(vcfhead)], rownames(expr_df))
n_samples <- length(samples)
print(paste0("Samples for both genotype and phenotype ", as.character(length(samples))))
if(length(samples)<100){
  print("Error: in matching samples in genotype and expression. Please check your gentoype files and expression files!Exit")
  q()}

gt_df <- get_maf_filtered_genotype(genotype_file, vcfhead, maf, rownames(expr_df))
#Order gene expression rows by gt sampels
indices <- match(row.names(gt_df), rownames(expr_df))
expr_df_match_gt <- expr_df[indices, ,drop = FALSE]
if(dim(gt_df)[1] != dim(expr_df_match_gt)[1]){
  print("Error: Selected genotype and expression do not have the same number of samples! Exit")
  q()
}else{
  gcta_expr_df=data.frame()
  ##out phenotype for gcta
  prefix=data.frame("FID"=rownames(expr_df_match_gt),"IID"=rownames(expr_df_match_gt))
  gcta_expr_df=cbind(prefix, expr_df_match_gt)
  write.table(gcta_expr_df, file = paste0(temp.outdir, CT, ".", chrom, ".gctapheno.txt"), quote = FALSE, col.names = FALSE, row.names = FALSE)
}

genes <- colnames(expr_df_match_gt)
n_genes <- length(genes)
  
# 4. Output h2 resutls
stash <- matrix(integer(0), nrow = 0, ncol = 8) %>% as.data.frame()
names(stash) <- c("Gene", "GeneID", "Chrom", "Start", "End", "VG/VP", "SE(VG/VP)", "Pval(VG/VP)")

for (i in 1:n_genes) {
	cat(i, "/", n_genes, "\n")
	gene <- genes[i]
	gene_name <- as.character(gene_annot$genename[gene_annot$geneid == gene])
	coords <- get_gene_coords(gene_annot, gene)
	cis_gt <- get_cis_genotype(gt_df, snp_annot, coords, cis_window)

	tryCatch({    
		if (ncol(cis_gt) >= 2) {
			write.table(colnames(cis_gt), file = paste0(temp.outdir, gene, ".snps.txt"), quote = FALSE, col.names = FALSE, row.names = FALSE)

			#Extract genotypes and build plink files
			command <- "/work/long_lab/qli/biosoft/plink"
			command <- paste0(command, " --bfile ", "/work/long_lab/qli/postdoc/MethExpr/Genotype_GTEx/genotype_wb/gtexV8_WGS_EUR_blood_genotype_PASS.vcf.chr",chrom)
			command <- paste0(command, " --extract ", temp.outdir, gene ,".snps.txt")
			command <- paste0(command, " --make-bed")
			command <- paste0(command, " --out ", temp.outdir, gene)
			system(command, intern = TRUE, ignore.stdout = TRUE)

			#Make grm for cis-variants around one gene
			command <- "/work/long_lab/qli/biosoft/gcta_1.93.2beta/gcta64"
			command <- paste0(command, " --bfile ", temp.outdir, gene)
			command <- paste0(command, " --autosome --make-grm")
			command <- paste0(command, " --out ", temp.outdir, gene)
			system(command, intern = TRUE)

			#Estimate h2 for each gene
			command <- "/work/long_lab/qli/biosoft/gcta_1.93.2beta/gcta64"
			command <- paste0(command, " --grm ", temp.outdir, gene)
			command <- paste0(command, " --pheno ", paste0(temp.outdir, CT, ".", chrom, ".gctapheno.txt"))
			command <- paste0(command, " --mpheno ", as.character(i))
			command <- paste0(command, " --reml --out ", temp.outdir, gene)
			system(command, intern = TRUE)

			#Collect h2 from *.hsq file
			var_value=NA
			se=NA
			pvalue=NA
			if (file.exists(paste0(temp.outdir, gene, ".hsq"))) {
			file_contents <- readLines(paste0(temp.outdir, gene, ".hsq"))
			patterns <- c("V\\(G\\)/Vp", "Pval")
			desired_lines <- c()
			for (pattern in patterns) {
			  regex_pattern <- paste0("^", pattern, "\\s+(\\S+)")
			  matching_values <- gsub(regex_pattern, "\\1", file_contents[grep(regex_pattern, file_contents)])
			  desired_lines <- c(desired_lines, matching_values)
			}
			# Print the extracted lines
			var_se <- unlist(split_values <- strsplit(desired_lines[1], "\t", fixed = TRUE))
			if(length(var_se)==2){
			  var_value=var_se[1]
			  se=var_se[2]
			}
			pvalue=desired_lines[2]
			}
		}
		stash[nrow(stash) + 1, ] <- c(gene, gene_name, chrom, coords[1], coords[2], var_value, se, pvalue)
	},error=function(e){})
}

fwrite(stash, paste0(analyse_prefix, "_", chrom, ".hsq.csv"))
