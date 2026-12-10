# TWAS

## PrediXCan []

###Install

###Run

###Key notes

## Fusion [Genotype files for each gene]

###Install

###Run
Put the *.sh file under each phenotype folder


###Key notes
1. Multiple models [select models with high predicted R2 by default]
2. BLSMM

"/work/long_lab/qli/AE-TWAS/GTEX_AE/AE-TWAS/WGCNA_12K_6modules/34/X_fam_SCZ/fusion_res/34_X_fam_SCZ_weights_1.sh"
Rscript /Fusion/fusion_twas-master/FUSION.compute_weights.R 
--bfile /work/long_lab/qli/AE-TWAS/GTEX_AE/AE-TWAS/WGCNA_12K_6modules/34/X_apo_fam_SCZ/ENSG00000099817.11 
--tmp ./tmp/ENSG00000099817.11 
--out ./ENSG00000099817.11 
--PATH_gemma /work/long_lab/qli/biosoft/gemma
--PATH_gcta /work/long_lab/qli/AE-TWAS/GTEX_AE/revision202408/Fusion/fusion_twas/gcta_nr_robust 
--hsq_set 0.2
--PATH_plink /work/long_lab/qli/biosoft/plink 
--models lasso,enet,top1,bslmm --hsq_p 1 --noclean --verbose 2

cd /work/long_lab/qli/AE-TWAS/GTEX_AE/AE-TWAS/WGCNA_12K_6modules/34/X_fam_SCZ/fusion_res/
mkdir tmp
ln -s ./ output


3. Focus [Fine-mapping for TWAS]
Focus: https://github.com/mancusolab/ma-focus?tab=readme-ov-file#get-started-with-example
```
Installation
git clone https://github.com/mancusolab/ma-focus.git
cd ma-focus
pip install .
```

```
focus /T1D_focus/1.sumstats.gz
./1000GP3_multiPop_allelesAligned/EUR/1000G.EUR.QC.allelesAligned.1
./X_T1D.db
--chr 1
--locations 38:EUR
--out ./X_T1D.1
```

Inputs:
- sumstats.gz
CHR     BP      SNP     A1      A2      BETA    SE      Z       N
1       843942  rs4040617       G       A       0.04678 0.06199310893188444     0.7546  4901

- LD ref: 1000GP.MP.FOCUS.tar.gz
- weights db files. Notes: import them using focus. 


Outputs:
TWAS Z-scores to P values
2 * pnorm(abs(Z), lower.tail = FALSE)
