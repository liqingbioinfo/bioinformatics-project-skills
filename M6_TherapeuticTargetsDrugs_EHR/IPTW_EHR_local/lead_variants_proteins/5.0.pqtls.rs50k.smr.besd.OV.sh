#!/bin/bash
#SBATCH --job-name=besd_maker_OV
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=7-0:0:0
#SBATCH --partition=single,lattice,parallel,cpu2013,cpu2019,theia
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/OV/ABO.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/OV/ABO.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/OV/NSF.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/OV/NSF.pqtls
