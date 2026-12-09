## run analysis using r4-base on AWS
library("methods")
library("glmnet")
library("stringr")
library("data.table")
library("dplyr")

setwd("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC-TWAS/update06302021/Splice")

"%&%" <- function(a,b) paste(a,b, sep = "")
prefix <- "CRC_UVA_Splice_model"

###### I. paramter ###### 
args <- commandArgs(trailingOnly=T)
chrom <- as.numeric(args[1])

###### II. input files ######
#snp_annot_file <- paste0("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC_RNA-seq/genotype/plink/MODELsnp.chr",chrom,".annotation.in.US.GWAS.uniq")
snp_annot_file <- paste0("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC_RNA-seq/genotype/plink/update-01102023/MODELsnp.chr",chrom,".annotation.in.US.GWAS.uniq") # 01-10-2023 updated, correct effect allele based on variant ID from VCF file
gwas_file <- paste0("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC_RNA-seq/genotype/plink/chr",chrom,".dose.R03.bim")

#genotype_file <- paste0("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC_RNA-seq/genotype/plink/chr", chrom,".dose.R03.txt")
genotype_file <- paste0("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC_RNA-seq/genotype/plink/chr", chrom,".gt.gt") # 01-10-2023 updated, genotype for effect allele

# vcf head
vcfhead <- read.table("/home/ec2-user/project1/chenzs/crctwas/UVA_CRC_RNA-seq/genotype/R0.3/vcf.head",header = F, stringsAsFactors = F)
vcfhead <- gsub("(VM\\d+)_\\S+","\\1",vcfhead,perl=T)

#splicing_file <- "UVA.leafcutter.bed.quantile_norm.txt_PEER_inverse.txt"
#splicing_file <- "UVA.leafcutter.bed.quantile_norm.txt_PEER_inverse.txt_12092022" # 12-09-2022 updated
splicing_file <-  "UVA.leafcutter.bed.quantile_norm.txt_PEER_inverse.txt_01032023" # 01032023 updated

###### III. set function  ######
snp_annot <- read.table(snp_annot_file, header = T, stringsAsFactors = F)
gwassnp <- read.table(gwas_file,head=FALSE)
colnames(gwassnp)[2] <- "varID"
snp_annot<-snp_annot[snp_annot$varID %in% gwassnp$varID,]
snp_annot$varID <- gsub("chr(\\S+)","\\1",snp_annot$varID,perl=TRUE)


get_splicing <- function(splicing_expression_file_name, gene_annot) {
  #splicing_df <- as.data.frame(read.table(splicing_expression_file_name, header = T, stringsAsFactors = F, row.names = 1))
  splicing_df <- as.data.frame(fread(splicing_expression_file_name, drop=F))
  row.names(splicing_df) <- unlist(splicing_df[,1])
  splicing_df <- splicing_df[,-1]
  colid <- grep(paste("^chr",chrom,":", sep=""),colnames(splicing_df))
  splicing_df_used <- splicing_df[,colid]
  splicing_df_used <- splicing_df_used[order(row.names(splicing_df_used)),]
  splicing_df_used
}

#old genotype
#get_maf_filtered_genotype <- function(genotype_file_name,  maf, samples) {
#  gt_df<- fread(genotype_file,sep="\t",header=T)
#  gt_df <- as.data.frame(gt_df)
#  row.names(gt_df) <- gt_df$IID
#  gt_df1 <- gt_df[gt_df$IID %in% samples,7:dim(gt_df)[2]]
#  effect_allele_freqs <- colMeans(gt_df1) / 2
#  gt_df1 <- as.data.frame(gt_df1)
#  gt_df1 <- gt_df1[,which((effect_allele_freqs >= maf) & (effect_allele_freqs <= 1-maf))]
#  colnames(gt_df1) <- gsub("chr(\\S+)_\\S+","\\1",colnames(gt_df1),perl=TRUE)
#  gt_df1 <- gt_df1[order(row.names(gt_df1)), ] 
#  gt_df1
#}

get_maf_filtered_genotype <- function(genotype_file_name, vcfhead, maf, samples,gwassnp) {
  gt_df<- fread(genotype_file,sep="\t",header=F)
  colnames(gt_df) <- vcfhead
  gt_df <- as.data.frame(gt_df)
  row.names(gt_df) <- gt_df$ID
  gt_df <- gt_df[,-c(1:5)]
  gt_df1 <- as.data.frame(t(gt_df))
  gt_df1 <- gt_df1[row.names(gt_df1) %in% samples,]
  gt_df1 <- gt_df1[,colnames(gt_df1) %in% gwassnp[,2]]
  effect_allele_freqs <- colMeans(gt_df1) / 2
  gt_df1 <- gt_df1[,which((effect_allele_freqs >= maf) & (effect_allele_freqs <= 1-maf))]
  colnames(gt_df1) <- gsub("chr(\\S+)","\\1",colnames(gt_df1),perl=TRUE)
  gt_df1 <- gt_df1[order(row.names(gt_df1)), ]
  gt_df1
}

get_splicing_coords <- function(splicing) {
  start <- as.numeric(gsub('chr\\d+:(\\d+):(\\d+):\\S+','\\1',splicing,perl=T)) 
  end <- as.numeric(gsub('chr\\d+:(\\d+):(\\d+):\\S+','\\2',splicing,perl=T))
  c(start, end)
}


get_cis_genotype <- function(gt_df, coords, cis_window) {
  snp_info <- snp_annot %>% filter((pos >= (coords[1] - cis_window)  & (pos <= (coords[2] + cis_window))))
  cis_gt <- gt_df[, colnames(gt_df) %in% snp_info$varID]
  cis_gt
}

do_elastic_net <- function(cis_gt, expr_adj, n_folds, cv_fold_ids, n_times, alpha) {
    cis_gt <- as.matrix(cis_gt)
    fit <- cv.glmnet(cis_gt, expr_adj, nfolds = n_folds, alpha = alpha, keep = TRUE, type.measure='mse', foldid = cv_fold_ids[,1], parallel = FALSE)
    lambda_seq <- fit$lambda
    cvms <- matrix(nrow=length(lambda_seq), ncol=n_times)
    fits <- list()
    fits[[1]] <- fit
    cvms <- matrix(nrow = 100, ncol = n_times)
    cvms[1:length(fit$cvm),1] <- fit$cvm
    for (i in 2:(n_times)) {
      fit <- cv.glmnet(cis_gt, expr_adj, lambda = lambda_seq, nfolds = n_folds, alpha = alpha, keep = FALSE, foldid = cv_fold_ids[,i], parallel = FALSE)
      fits[[i]] <- fit
      cvms[1:length(fit$cvm),i] <- fit$cvm
    }
    avg_cvm <- rowMeans(cvms)
    best_lam_ind <- which.min(avg_cvm)
    best_lambda <- lambda_seq[best_lam_ind]
    out <- list(cv_fit = fits[[1]], min_avg_cvm = min(avg_cvm, na.rm = T), best_lam_ind = best_lam_ind, best_lambda = best_lambda)
    out
}

evaluate_performance <- function(cis_gt, expr_adj, fit, best_lam_ind, best_lambda, cv_fold_ids, n_folds) {
  n_nonzero <- fit$nzero[best_lam_ind]
  if (n_nonzero > 0) {
    R2 <- rep(0, n_folds)
    for (j in (1:n_folds)) {
      fold_idxs <- which(cv_fold_ids[,1] == j)
      tss <- sum(expr_adj[fold_idxs]**2)
      rss <- sum((expr_adj[fold_idxs] - fit$fit.preval[fold_idxs, best_lam_ind])**2)
      R2[j] <- 1 - (rss/tss)
    }
    best_fit <- fit$glmnet.fit
    expr_adj_pred <- predict(best_fit, as.matrix(cis_gt), s = best_lambda)
    tss <- sum(expr_adj**2)
    rss <- sum((expr_adj - expr_adj_pred)**2)
    
    n_samp <- length(expr_adj)
    weights <- best_fit$beta[which(best_fit$beta[,best_lam_ind] != 0), best_lam_ind]
    weighted_snps <- names(best_fit$beta[,best_lam_ind])[which(best_fit$beta[,best_lam_ind] != 0)]
    R2_mean <- mean(R2)
    R2_sd <- sd(R2)
    inR2 <- 1 - (rss/tss)
    # Old way
    pred_perf <- summary(lm(expr_adj ~ fit$fit.preval[,best_lam_ind]))
    pred_perf_rsq <- pred_perf$r.squared
    
    pred_perf_pval <- pred_perf$coef[2,4]
    out <- list(weights = weights, n_weights = n_nonzero, weighted_snps = weighted_snps, R2_mean = R2_mean, R2_sd = R2_sd,
                inR2 = inR2, pred_perf_rsq = pred_perf_rsq, pred_perf_pval = pred_perf_pval)
  } else {
    out <- list(weights = NA, n_weights = n_nonzero, weighted_snps = NA, R2_mean = NA, R2_sd = NA,
                inR2 = NA, pred_perf_rsq = NA, pred_perf_pval = NA)
  }
  out
}

do_covariance <- function(splicing_id, cis_gt, rsids, varIDs, out_file) {
  #model_gt <- as.data.frame(cis_gt[,colnames(cis_gt) %in% varIDs])
  #model_gt <- as.matrix(model_gt[,order(colnames(model_gt))])
  model_gt <- cis_gt[,varIDs, drop=FALSE]
  geno_cov <- cov(model_gt)
  cov_df <- data.frame(gene=character(),rsid1=character(),rsid2=character(), covariance=double())
  for (i in 1:length(rsids)) {
    for (j in i:length(rsids)) {
      cov_df <- tryCatch(rbind(cov_df, data.frame(gene=splicing_id,rsid1=rsids[i], rsid2=rsids[j], covariance=geno_cov[i,j])),
                         error = function(cond) browser())
    }
  }
  write.table(cov_df, file = out_file, append = TRUE, quote = FALSE, col.names = FALSE, row.names = FALSE, sep = " ")
}


###### IV. run analysis ######
    # parameter for analysis 
    maf=0.05
    n_times=3
    n_k_folds=10
    cis_window=1000000 ## 500kb flanking
    alpha=0.5
    # inite analysis
    splicing_df <- get_splicing(splicing_file, chrom)
    samples <- rownames(splicing_df)
    n_samples <- length(samples)
    splicings <- colnames(splicing_df)
    n_splicings <- length(splicing_df)
    gt_df <- get_maf_filtered_genotype(genotype_file, vcfhead, maf, samples,gwassnp)
  
    seed <- NA
    seed <- ifelse(is.na(seed), sample(1:1000000, 1), seed)
    set.seed(seed)
    cv_fold_ids <- matrix(nrow = n_samples, ncol = n_times)
    for (j in 1:n_times)
    cv_fold_ids[,j] <- sample(1:n_k_folds, n_samples, replace = TRUE)
  
    # output file
    model_summary_file <- './summary-1mb-01112023/' %&% prefix %&% '_chr' %&% chrom %&% '_model_summaries.txt'
    model_summary_cols <- c('splicing_id', 'gene_name', 'alpha', 'cv_mse', 'lambda_iteration', 'lambda_min', 'n_snps_in_model',
                          'cv_R2_avg', 'cv_R2_sd', 'in_sample_R2', 'pred_perf_R2', 'pred_perf_pval')
    write(model_summary_cols, file = model_summary_file, ncol = 12, sep = '\t')
  
    weights_file <- './summary-1mb-01112023/' %&% prefix %&% '_chr' %&% chrom %&% '_weights.txt'
    weights_col <- c('splicing', 'rsid', 'varID', 'ref', 'alt', 'beta')
    write(weights_col, file = weights_file, ncol = 6, sep = '\t')
  
    covariance_file <- './summary-1mb-01112023/' %&% prefix %&% '_chr' %&% chrom %&% '_covariances.txt'
    covariance_col <- c('GENE', 'RSID1', 'RSID2', 'VALUE')
    write(covariance_col, file = covariance_file, ncol = 4, sep = ' ')
  
  for (i in 1:n_splicings) {

    cat(i, "/", n_splicings, "\n")
    splicing <- splicings[i]
    gene_name <- sub('\\S+:(ENSG\\S+)','\\1',splicing,perl=T)
    model_summary <- c(splicing, gene_name, alpha, NA, NA, NA,0, NA, NA, NA, NA, NA)
    coords <- get_splicing_coords(splicing)
    cis_gt <- get_cis_genotype(gt_df, coords, cis_window)
    if (ncol(as.data.frame(cis_gt)) >= 2){	
      adj_splicing <- splicing_df[,i]
      elnet_out <- do_elastic_net(cis_gt, adj_splicing, n_k_folds, cv_fold_ids, n_times, alpha)
      if (length(elnet_out) > 0) {
        eval <- evaluate_performance(cis_gt, adj_splicing, elnet_out$cv_fit, elnet_out$best_lam_ind, elnet_out$best_lambda, cv_fold_ids, n_k_folds)
        model_summary <- c(splicing, gene_name, alpha, elnet_out$min_avg_cvm, elnet_out$best_lam_ind,
			   elnet_out$best_lambda, eval$n_weights, eval$R2_mean, eval$R2_sd, eval$inR2,
			   eval$pred_perf_rsq,eval$pred_perf_pval)
        if (eval$n_weights > 0) {
          weighted_snps_info <- snp_annot %>% filter(varID %in% eval$weighted_snps) %>% select(SNP,varID, ref , effect)
          if (nrow(weighted_snps_info) == 0)
            browser()
          weighted_snps_info$splicing <- splicing
          weighted_snps_info <- weighted_snps_info %>% merge(data.frame(weights = eval$weights, varID=eval$weighted_snps), by = 'varID') %>% select(splicing, SNP, varID, ref, effect, weights)
          write.table(weighted_snps_info, file = weights_file, append = TRUE, quote = FALSE, col.names = FALSE, row.names = FALSE, sep = '\t')
	  do_covariance(splicing, cis_gt, weighted_snps_info$SNP, weighted_snps_info$varID, covariance_file)
        }
      }
    }
  write(model_summary, file = model_summary_file, append = TRUE, ncol = 12, sep = '\t')
}
