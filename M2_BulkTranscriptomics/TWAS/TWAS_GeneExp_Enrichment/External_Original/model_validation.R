
library("methods")
#library("glmnet")
library("stringr")
library("data.table")
library("dplyr")

path <- getwd()
setwd(path)
#setwd("/home/ec2-user/project1/chenzs/crctf/twas")

"%&%" <- function(a,b) paste(a,b, sep = "")
prefix <- "CRC_TF_UVA_model"

###### I. paramter ###### 
args <- commandArgs(trailingOnly=T)
chrom <- as.numeric(args[1])

###### II. input files ######
# snp annotation
#snp_annot_file <- paste0("/home/ec2-user/project1/chenzs/crctf/twas/snp_used/gtex/GTEx_MODELsnp.chr",chrom,".annotation.in.GWAS")
snp_annot_file <- paste0("/home/ec2-user/project1/chenzs/crctf/twas/snp_used/gtex/GTEx_MODELsnp.chr",chrom,".annotation.in.UK_US.GWAS") #08162023 update
# genotype file
genotype_file <- paste0("/home/ec2-user/project1/chenzs/crctwas/gtex/genotype/gtexV8_WGS_EUR_blood_genotype_PASS.vcf.chr", chrom,".gt.gt")
# gene annotation
gene_annot_file <- "/home/ec2-user/project1/chenzs/public_data/STAR-index/hg38/100bp/gencode.v26.annotation.gene.gtf"
# gene expression
expression_file <- "/home/ec2-user/project1/chenzs/crctwas/gtex/expression/GTEx_Colon_Transverse_expression.txt_QN_inverse_PEER_inverse_02092023"
# vcf head
vcfhead <- read.table("/home/ec2-user/project1/chenzs/crctwas/gtex/genotype/vcf.head",header = F, stringsAsFactors = F)
vcfhead <- as.character(vcfhead[1,])

###### III. set function  ######
snp_annot <- read.table(snp_annot_file, header = T, stringsAsFactors = F)

get_gene_annotation <- function(gene_annot_file_name, chrom)
{
    gene_df <- read.table(gene_annot_file,header=F,stringsAsFactors =F,sep="\t",fill=T)
    gene_df1 <- filter(gene_df,V3 %in% "gene")
    geneid <- str_extract(gene_df1[,9], "ENSG\\d+.\\d+")
    genename <- gsub("gene_name (\\S+);","\\1",str_extract(gene_df1[,9], "gene_name (\\S+);"), perl=T)
    gene_used <- as.data.frame(cbind(geneid,genename,gene_df1[,c(1,4,5,3)]))
    colnames(gene_used) <- c("geneid","genename","chr","start","end","anno")
    gtf_used <- filter(gene_used,gene_used[,3] %in% ('chr' %&% chrom))
    gtf_used
}


get_gene_expression <- function(gene_expression_file_name, gene_annot) {
  expr_df <- as.data.frame(read.table(gene_expression_file_name, header = T, stringsAsFactors = F, row.names = 1))
  expr_df <- expr_df %>% select(one_of(intersect(gene_annot$geneid, colnames(expr_df))))
  expr_df <- expr_df[order(row.names(expr_df)), ]
  expr_df
}

get_maf_filtered_genotype <- function(genotype_file_name, vcfhead, maf, samples) {
  gt_df<- fread(genotype_file,sep="\t",header=F)
  colnames(gt_df) <- vcfhead
  gt_df <- as.data.frame(gt_df)
  row.names(gt_df) <- gt_df$ID
  gt_df <- gt_df[,-c(1:5)]
  gt_df1 <- as.data.frame(t(gt_df))
  gt_df1 <- gt_df1[row.names(gt_df1) %in% samples,]
  effect_allele_freqs <- colMeans(gt_df1) / 2
  gt_df1 <- gt_df1[,which((effect_allele_freqs >= maf) & (effect_allele_freqs <= 1-maf))]
  gt_df1 <- gt_df1[order(row.names(gt_df1)), ]
  gt_df1
}


get_gene_coords <- function(gene_annot, gene) {
  row <- gene_annot[which(gene_annot$geneid == gene),]
  c(row$start, row$end)
}


get_cis_genotype <- function(gt_df, snp_annot, coords, cis_window) {
  snp_info <- snp_annot %>% filter((pos >= (coords[1] - cis_window)  & (pos <= (coords[2] + cis_window))))
  cis_gt <- gt_df[, colnames(gt_df) %in% snp_info$varID]
  cis_gt
}

###### IV. run analysis ######
    # parameter for analysis 
    maf=0.05
    # inite analysis
    gene_annot <- get_gene_annotation(gene_annot_file, chrom)
    expr_df <- get_gene_expression(expression_file, gene_annot)
    samples <- rownames(expr_df)
    n_samples <- length(samples)
    genes <- colnames(expr_df)
    n_genes <- length(expr_df)
    gt_df <- get_maf_filtered_genotype(genotype_file, vcfhead, maf, samples)
    colnames(gt_df) <- gsub("chr(\\d+)_(\\d+)_(\\S+)_(\\S+)_b38","\\1:\\2:\\3:\\4",colnames(gt_df),perl=T)

    samples <- intersect(row.names(expr_df),row.names(gt_df))
    expr_df <- expr_df[row.names(expr_df) %in% samples,]
    #dim(expr_df)
    n_samples <- length(samples)

  
    # genes in  prediction models in UVA
    wei_file=paste0("/home/ec2-user/project1/chenzs/crctf/twas/summary-03012023/CRC_UVA_model_chr",chrom,"_weights.txt")
    wei <- read.table(wei_file,header=T)

    gene_used <- intersect(colnames(expr_df),wei[,1])
    n_genes <- length(gene_used)

    # output file
  
    gtex_eval_file <- './eval_08162023/' %&% prefix %&% '_eval_in_GTEx_chr' %&% chrom %&% '.txt'
    eval_col <- c('gene', 'gene_name', 'n_snp_in_gtex', 'r2_in_gtex',"pvalue_r2_in_gtex")
    write(eval_col, file = gtex_eval_file, ncol = 5, sep = '\t')
  
  for (i in 1:n_genes) {

    cat(i, "/", n_genes, "\n")
    gene <- gene_used[i]
    gene_name <- as.character(gene_annot$genename[gene_annot$geneid == gene])
    model_eval <- c(gene, gene_name, NA,NA)
    snps <- wei[wei$gene_id ==gene,][,3]
    snps_gt <- gt_df[,colnames(gt_df) %in% snps]
    snps_gt <- as.matrix(snps_gt)
    n_snps_inGTEx <- dim(snps_gt)[2]

    tryCatch({

    if (ncol(snps_gt) >= 1) {
      adj_expression <- expr_df[,colnames(expr_df) %in% gene]
      xx <-summary(lm(adj_expression ~ snps_gt[,1:dim(snps_gt)[2]]))
      gtex_eval_rsq <- as.numeric(xx[9])
 
      fstat <- as.numeric(xx$fstatistic[1])
      df1 <- as.numeric(xx$fstatistic[2])
      df2 <- as.numeric(xx$fstatistic[3])
      pv <- pf(fstat,df1,df2,lower.tail=F)

      model_eval <- c(gene,gene_name,n_snps_inGTEx,gtex_eval_rsq,pv)
      write(model_eval, file = gtex_eval_file, append = TRUE,ncol=5,sep="\t")
    }
    },error=function(e){})
    
  }
