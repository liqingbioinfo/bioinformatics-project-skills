#!/bin/bash
#SBATCH --job-name=besd_maker_Lung
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=7-0:0:0
#SBATCH --partition=single,parallel,cpu2022,cpu2019,theia
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/GIPC2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/GIPC2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TRIM40.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TRIM40.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/LTB.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/LTB.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/CFB.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/CFB.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/HCG22.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/HCG22.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/FKBPL.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/FKBPL.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/ATP6V1G2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/ATP6V1G2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/AGER.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/AGER.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/DXO.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/DXO.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/CD164.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/CD164.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TREH.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TREH.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/SCN4B.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/SCN4B.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TMEM25.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TMEM25.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/MIA.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/MIA.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TNFRSF6B.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/Lung/TNFRSF6B.pqtls
