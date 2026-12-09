#!/bin/bash

#SBATCH --job-name=clumpEUEA
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=40G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0




# Set the directory containing the reference data and the GWAS results
REF_DIR="/nobackup/sbcs/chenz27/For_others/GuoLab/Reference/1KG_hg38/EUR/processed"
GWAS_DIR="/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/clumping/input"
OUT_DIR="/nobackup/sbcs/lyul1/GWAS_SS/IBD/IBD_sign/clumping/output/EASEURgwas/EURref"
EX_DIR="/nobackup/sbcs/lyul1/Reference/1KG_hg38/allsamples/EUR/processed/missingid"
mkdir -p "$OUT_DIR"
# mkdir -p "$EX_DIR"


GWAS_FILES=("EASEUR_cd_5e-8.txt" "EASEUR_ibd_5e-8.txt" "EASEUR_uc_5e-8.txt" "EASEUR_ibd_all_5e-8.txt")
      

# loop through each GWAS file
for gwas_file in "${GWAS_FILES[@]}"; do
    # Extract the base name of the GWAS file (without extension)
    base_name=$(basename "$gwas_file" .txt)

    # loop through each chr
    for chr in {1..22}; do
            # generate a list of variants with duplicate/missing IDs (".")  missing_id_exclude_chr1.txt
       #  awk '$2 == "."' "$REF_DIR/chr${chr}.EUR.bim" > "$EX_DIR/missing_id_exclude_chr${chr}.txt"   
        awk '{if(a[$2]++) print $2}' "$REF_DIR/chr${chr}.EUR.bim" > "$EX_DIR/duplicate_exclude_chr${chr}.txt"



        # LD clumping for the current GWAS file and chr   chr1.EUR.bim (excluded "." id) 
                          
        /home/lyul1/plink --bfile "$REF_DIR/chr${chr}.EUR" \
                  --clump "$GWAS_DIR/$gwas_file" \
                  --clump-p1 5e-8 \
                  --clump-r2 0.6 \
                  --clump-kb 500 \
                  --keep-allele-order \
                  --exclude "$EX_DIR/duplicate_exclude_chr${chr}.txt" \
                  --out "$OUT_DIR/${base_name}_chr${chr}_clumped"

    done
done

# Combine results for each GWAS file across all chromosomes
for gwas_file in "${GWAS_FILES[@]}"; do
    base_name=$(basename "$gwas_file" .txt)
    cat "$OUT_DIR/${base_name}_chr"*"_clumped.clumped" > "$OUT_DIR/${base_name}_all_clumped.clumped"
done