library(coloc)
library(hash)
library(data.table)
library(stats)
library(dplyr)

args = commandArgs(trailingOnly=TRUE)

ea.prots <- data.frame(read.csv("/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/SynapseUKB/sixcancers.sig.snp-protein.csv"))
ea.prots<-ea.prots #[519:849, ]
ea.sig=ea.prots[ea.prots$Protein != "", ]

gtex_tsname_index=as.numeric(args[1]) #BRCA, ... Whole_Blood
gtex_tsname_vec=c("Breast_Mammary_Tissue","Lung","Ovary","Pancreas","Prostate","Colon_Transverse","Whole_Blood")
gtex_tsname_samplesize=c(329,436,138,243,181,294,558)
gtex_tsname=gtex_tsname_vec[gtex_tsname_index]
dir.create(file.path("/work/long_lab/qli/Proteomics/colocalization/coloc_res_eqtls_pqtls_tss500k_ukb",gtex_tsname,fsep="/"), showWarnings = FALSE)

system.time(for(i in 1:dim(ea.sig)[1]){
	print(i)
  pnames <- ea.sig[i,22]
	tsname <- ea.sig[i,1] #tissue specific proteins
	rsname <- ea.sig[i,2]
	print(paste0(tsname, "_", pnames))
	
	eqtls_exsits=FALSE
	pqtls_exsits=FALSE
	gwas_exsits=FALSE
	pph4_pqtlseqtls <- NULL
	pph4_pqtlsgwas <- NULL
	
	##Part 1: pQTLs and eQTLs colocalization
	if (file.exists(paste0("/work/long_lab/qli/Proteomics/colocalization/eqtls_tss500k_ukb/",gtex_tsname,"/",tsname,".",pnames,".",rsname,".eqtls.csv"))){eqtls_exsits=TRUE}
	
	if (file.exists(paste0("/work/long_lab/qli/Proteomics/colocalization/eqtls_pqtls_tss500k_ukb/",tsname,"/",pnames,".",rsname,".pqtls.csv"))){pqtls_exsits=TRUE}
	
	if(eqtls_exsits && pqtls_exsits){
		print("reading eqtls")  #Chr,SNP,Bp,A1,A2,A1FREQ,Beta,se,p
		eqtls = fread(paste0("/work/long_lab/qli/Proteomics/colocalization/eqtls_tss500k_ukb/",gtex_tsname,"/",tsname,".",pnames,".",rsname,".eqtls.csv"),sep=",")
		eqtls = eqtls[complete.cases(eqtls), ]
		eqtls <- eqtls %>% mutate(minor_freq = ifelse(A1FREQ<=0.5, A1FREQ, 1-A1FREQ))
		eqtls <- eqtls %>% mutate(P_nonzeros = ifelse(p==0, 1E-300, p))
		eqtls = eqtls[eqtls$minor_freq<1, ]
		eqtls = eqtls[eqtls$minor_freq>=0.01, ]
		eqtls = eqtls[eqtls$P_nonzeros<0.5, ]
		
		print("reading pqtls") #rsids,Chrom,Pos,effectAllele,otherAllele,ImpMAF,meta_beta,meta_se,meta_Pvalue,Tag,Counted_allele_in_regression,Poshg19,N
		pqtls = fread(paste0("/work/long_lab/qli/Proteomics/colocalization/eqtls_pqtls_tss500k_ukb/",tsname,"/",pnames,".",rsname,".pqtls.csv"),sep=",")
		pqtls = pqtls[complete.cases(pqtls), ]
		pqtls <- pqtls %>% mutate(P_nonzeros = ifelse(P==0, 1E-300, P))
		pqtls <- pqtls %>% mutate(minor_freq = ifelse(A1FREQ<=0.5, A1FREQ, 1-A1FREQ))
		pqtls = pqtls[pqtls$minor_freq<1, ]
		pqtls = pqtls[pqtls$minor_freq>=0.01, ]
		pqtls = pqtls[pqtls$P_nonzeros<0.5, ]
	
		common = intersect(as.character(pqtls$rs),as.character(eqtls$SNP))
		print(length(common))
		if(length(common)>0){
			eqtls.1 = eqtls[match(as.character(common),as.character(eqtls$SNP)),]
			pqtls.1 = pqtls[match(as.character(common),as.character(pqtls$rs)),]
			#pqtls.1$N <- gsub("nocommon.*", pqtls.1$N[1], pqtls.1$N)
			eqtl_sample_vec = rep(gtex_tsname_samplesize[gtex_tsname_index], dim(eqtls.1)[1])
			
			ds1 = list(eqtls.1$SNP, as.numeric(eqtl_sample_vec), as.numeric(eqtls.1$P_nonzeros), as.numeric(eqtls.1$minor_freq))
			names(ds1) = c("snp","N","pvalues","MAF")
			ds2 = list(pqtls.1$rs,as.numeric(pqtls.1$N), as.numeric(pqtls.1$P_nonzeros), as.numeric(pqtls.1$minor_freq))
			names(ds2) = c("snp","N","pvalues","MAF")

			ds1$snp = as.character(ds1$snp)
			ds2$snp = as.character(ds2$snp);
			ds1$type = ds2$type = "quant"
			c1 = coloc.abf(ds1, ds2)
			pph4_pqtlseqtls <- rbind(pph4_pqtlseqtls,c1$summary[-1])
			write.table(pph4_pqtlseqtls,paste0("/work/long_lab/qli/Proteomics/colocalization/coloc_res_eqtls_pqtls_tss500k_ukb/",gtex_tsname,"/",tsname,".",pnames,".",rsname,".pqtlseqtls.coloc.txt"),col.names = T,row.names = F,quote = F)
		}else{
			print("No common rs found among two datasets")
		}
	}else if (pqtls_exsits){
		print("eqtls does not exist")
	}else if(eqtls_exsits){
		print("pqtls does not exist")
	}else{
		print("Neither pqtls nor eqtls exist")
	}
})