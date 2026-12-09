import pandas as pd
import numpy as np
import re
import sys
import os

### Create the file (containing one ChIP-seq for each TFs)
risk_tfs = pd.read_csv("/panfs/accrepfs.vampire/nobackup/sbcs/liq17/ref/Cistrom/Risks_TFs_20250128.csv")
risk_tfs_crc = risk_tfs[risk_tfs["Cancer"]=="Colorectal"]
column_heads=["DCid","Species","GSMID","Factor","Cell_line","Cell_type","Tissue_type","FastQC","UniquelyMappedRatio","PBC","PeaksFoldChangeAbove10","FRiP","PeaksUnionDHSRatio"]
tfs=pd.read_csv("/nobackup/sbcs/liq17/ref/Cistrom/202311/human_factor_full_QC.txt_pass_all_quality.txt_Colon",sep="\t", header=None)
tfs.columns = column_heads
tfs_in_risk_crc_tfs=tfs[tfs["Factor"].isin(risk_tfs_crc["Risk_TFs"])]
tfs_in_risk_crc_tfs_sort = tfs_in_risk_crc_tfs.sort_values(by=["Factor","PeaksFoldChangeAbove10"], ascending=False)
tfs_in_risk_crc_tfs_sort_dropdup = tfs_in_risk_crc_tfs_sort.drop_duplicates(subset=["Factor"]) # keep the track with most peaks
tfs_in_risk_crc_tfs_sort_dropdup.to_csv("/ref/Cistrom/CRC_51_TFs_tracks.csv", index=False)

###===main===####                
script_path = "/ref/Cistrom/tfs_occupy_gwas_ss_utiles.py"
spec = importlib.util.spec_from_file_location("script", script_path)
md = importlib.util.module_from_spec(spec)
spec.loader.exec_module(md)
functions = [func for func in dir(md) if callable(getattr(md, func)) and not func.startswith("__")]

### To generate matrix for GWAS variants occupied by TFs
tfs_in_risk_crc_tfs_sort_dropdup=pd.read_csv("/ref/Cistrom/CRC_51_TFs_tracks.csv")
tfs_in_risk_crc_tfs_sort_dropdup["DCid"]=tfs_in_risk_crc_tfs_sort_dropdup["DCid"].astype("str")

# 1. List your TF bed file
tfs_in_risk_crc_tfs_sort_dropdup["bedfiles"]="/ref/Cistrom/202501/hg38_tranfac/"+tfs_in_risk_crc_tfs_sort_dropdup["DCid"]+"_peaks.bed"
tf_bed_files = ( tfs_in_risk_crc_tfs_sort_dropdup
    .set_index("DCid")["bedfiles"]
    .to_dict())

# 2. Build the interval dictionary for each TF
print("Reading and merging intervals for each TF...")
tf_interval_dict = md.build_tf_interval_dicts(tf_bed_files)

# 3. Read the SNP file, generate occupancy matrix, write to output
# EUREAS250K
#snp_file = "/nobackup/sbcs/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/MetaXcan-EUR-EAS-250K/chr1_22.chr_pos.tsv"          # e.g., 10M SNP lines
#output_file = "/nobackup/sbcs/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/MetaXcan-EUR-EAS-250K/CRC_51TFs_occupied_chr1_22.chr_pos.tsv"

# EUR180K
snp_file = "/nobackup/sbcs/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/MetaXcan-UK-US/hg38/chr1_22.chr_pos.tsv"
output_file = "/nobackup/sbcs/liq17/Cancer_GWAS_SS/CRC_GWAS_SS/MetaXcan-UK-US/hg38/CRC_51TFs_occupied_chr1_22.chr_pos.tsv"
print("Generating TF occupancy matrix...")
output_LE1=True
md.generate_tf_occupancy_matrix(snp_file, tf_interval_dict, output_file, output_LE1)
print(f"Done. Results are in {output_file}.")
