#!/bin/bash
#SBATCH --job-name=besd_maker_BRCA
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=7-0:0:0
#SBATCH --partition=single,parallel,cpu2022,cpu2019,theia
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/MAN1A2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/MAN1A2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/REG4.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/REG4.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PDZK1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PDZK1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CA14.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CA14.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CTSS.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CTSS.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/ECM1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/ECM1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SV2A.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SV2A.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PKLR.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PKLR.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/EFNA1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/EFNA1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/ADAM15.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/ADAM15.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SCAMP3.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SCAMP3.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PRELP.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PRELP.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/POMC.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/POMC.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/TP53I3.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/TP53I3.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/RALB.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/RALB.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/INHBB.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/INHBB.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CASP8.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CASP8.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CASP10.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CASP10.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PTH1R.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PTH1R.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CSF2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CSF2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/TRIM40.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/TRIM40.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PON2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PON2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PON3.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PON3.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PON1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PON1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SNX15.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SNX15.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/MANSC4.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/MANSC4.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PXN.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PXN.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SAT2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SAT2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/ENPP7.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/ENPP7.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/COMP.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/COMP.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/GDF15.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/GDF15.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/LRRC25.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/LRRC25.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/NCAN.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/NCAN.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SUGP1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/SUGP1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CD177.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CD177.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PLAUR.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/PLAUR.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CHGB.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/CHGB.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/LGALS1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/LGALS1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/NPTXR.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_ukb/BRCA/NPTXR.pqtls
