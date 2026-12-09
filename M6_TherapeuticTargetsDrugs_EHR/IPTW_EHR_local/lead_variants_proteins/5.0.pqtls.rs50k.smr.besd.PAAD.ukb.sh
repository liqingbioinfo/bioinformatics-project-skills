#!/bin/bash
#SBATCH --job-name=besd_maker_PAAD
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=7-0:0:0
#SBATCH --partition=single,parallel,cpu2022,cpu2019,theia
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/OBP2B.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/OBP2B.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/ADAMTS13.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/ADAMTS13.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/ABO.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/ABO.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/GRP.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/PAAD/GRP.pqtls
