suppressMessages(library(dplyr))
suppressMessages(library(data.table))
suppressMessages(library(tidyr))
suppressMessages(library("coloc"))
suppressMessages(library(purrr))
suppressMessages(library(readxl))
suppressMessages(library(arrow))
args <- commandArgs(trailingOnly = TRUE)

################################
####Step 1: Define variables####
################################
flank_length <- 500000

GWAS_ss_root="/nobackup/sbcs/liq17/Cancer_GWAS_SS/"
xqtls_root="/nobackup/sbcs/liq17/XQTLS/sQTLs/EUR/processed/"
out_root="/nobackup/sbcs/liq17/XQTLS/coloc_res/"
xqtl_db="gtex_sqtl_wb"

################################
####Step 2: Load functions####
################################
source("/nobackup/sbcs/liq17/XQTLS/src/coloc_gwas_xqtl_support.R")

################################
####Step 3: coloc ##############
################################
leadvariants_df<- data.frame(read_excel("/nobackup/sbcs/liq17/XQTLS/lead_variants_ccvs/Sixcancer_leadvariants_ccvs.xlsx", sheet = "S1", col_names = TRUE, skip = 1))

#Define a list to store resutls
stash <- matrix(integer(0), nrow = 0, ncol = 11) %>% as.data.frame()
names(stash) <- c(
   "disease", "lead_variant", "chr", "pos", "geneid", "nsnps",
   "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"
   )

geneid_in_phenoid<-function(geneid, phenoid){
	query_res=FALSE
	for(item in phenoid){
		if(str_detect(item, geneid)){
		query_res=TRUE
		break
		}
	}
	return(query_res)
}

for (row_index in 1:dim(leadvariants_df)[1]) {
	##Load GWAS lead variants and the flank gwas variants 
	lead_variant = leadvariants_df[row_index,"Lead.variant"]
	disease = leadvariants_df[row_index,"Cancer"]
	chr = leadvariants_df[row_index,"CHR"]
	pos = leadvariants_df[row_index,"BP_HG38"]
	gwas_variants_flank_leadvariant = get_gwas_variants_for_leadvariant(GWAS_ss_root, disease, chr, pos, flank_length)
	
	##Load sqtl/sQTLs
	sqtls=read_parquet(paste0(xqtls_root, "Whole_Blood.v8.EUR.sqtl_allpairs.chr", chr, ".rs.parquet"))
	
	##Load genes in the same chrome as GWAS lead variants
	cisgenes=get_cisgene_annotation("/nobackup/sbcs/liq17/ref/gencode.v26.annotation.gtf", chr, pos, flank_length)
	n_geneids=dim(cisgenes)[1]
	
	for(i in 1:n_geneids){
		geneid <- cisgenes$geneid[i]
		cat(geneid, ":", i, "/", n_geneids, "\n")
		##Load sQTLs from chrom sQTLs files
		gene_id <- str_extract(geneid, "^ENSG\\d+")
		sqtls_exists=geneid_in_phenoid(gene_id, unique(sqtls$phenotype_id)) #'phenotype_id', 'variant_id', 'tss_distance', 'af', 'ma_samples','ma_count', 'pval_nominal', 'slope', 'slope_se'
		if(sqtls_exists){
			ss.geneid <- filter(sqtls, str_detect(phenotype_id, gene_id))
			##splite by alternative splicing
			sp_geneids<-unique(ss.geneid$phenotype_id)
			for(sp_geneid in  sp_geneids){
				print(sp_geneid)
				ss.sp_geneid <- filter(ss.geneid, str_detect(phenotype_id, sp_geneid))
				ss.sp_geneid <- ss.sp_geneid[!duplicated(ss.sp_geneid$SNP), ]
				ss.sp_geneid <- filter(ss.sp_geneid, P>0 & P<1)
				ss.sp_geneid <- as.data.frame(ss.sp_geneid)
				rownames(ss.sp_geneid) <- ss.sp_geneid$SNP
				
				###Match pQTLs and GWAS variants 
				match_xqtl_gwas = matching_xqtls_and_gwas(gwas_variants_flank_leadvariant, ss.sp_geneid)
				
				###Conduct coloc when over 50? variants overlapped between GWAS and pQTLs
				coloc_res=c("NA","NA","NA","NA","NA","NA")
				if(nrow(match_xqtl_gwas)>=50){
						ds1 = list(beta=match_xqtl_gwas$BETA_g, varbeta=(match_xqtl_gwas$SE_g)^2, 
								   pvalues=match_xqtl_gwas$PVALUE, snp=match_xqtl_gwas$SNP, 
								   type = "cc", N = sample_size_dict[[paste0(disease,"_ss")]])
						ds2 = list(beta=match_xqtl_gwas$BETA_x, varbeta=(match_xqtl_gwas$SE_x)^2, 
								   pvalues=match_xqtl_gwas$P, snp=match_xqtl_gwas$SNP,
								   type = "quant", N = sample_size_dict[[paste0(disease,"_sqtl")]])
						result <- coloc.abf(ds1, ds2, MAF=match_xqtl_gwas$maf)
						##Store coloc results if exits
						coloc_res=unlist(result$summary)
						if(coloc_res[6]>=0.5){fwrite(result$result, paste0(out_root,xqtl_db,"_",disease,"_",lead_variant,"_",sp_geneid,".coloc.csv"))}
				}else{
					cat("Skipping ",sp_geneid," no overlap btw gwas region and xqtl.\n")
				}
				stash[nrow(stash) + 1, ] <- c(disease, lead_variant, chr, pos, sp_geneid, coloc_res)
			}
		}else{
			cat("Skipping ",geneid," no xqtl file.\n")
		}
		}
	}
fwrite(stash, paste0(out_root,xqtl_db,"_",as.character(flank_length/1000),"K.csv"))