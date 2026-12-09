#!/bin/bash

conda activate spredixcan
./path/to/src/MetaXcan/software/SPrediXcan.py --model_db_path GTEX_colontrans_ABS.db --covariance GTEX_colontrans_ABS_cov.txt.gz --gwas_folder ../GWAS_SS/MetaXcan-UK-US/ --gwas_file_pattern ".*gz" --snp_column SNP --effect_allele_column A1 --non_effect_allele_column A2 --beta_column BETA  --pvalue_column P --output_file  GTEX_colontrans_ABS.TWAS --verbosity 1
