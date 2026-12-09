#!/bin/bash
#SBATCH --job-name=besd_maker_Lung
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=7-0:0:0
#SBATCH --partition=single,lattice,parallel,cpu2013,cpu2019,theia
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/DNAJB4.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/DNAJB4.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/AIF1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/AIF1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/APOM.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/APOM.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/C2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/C2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/MICA.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/MICA.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/MICB.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/MICB.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/NCR3.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/NCR3.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/CLIC1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/CLIC1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/CFB.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/CFB.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HSPA1A.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HSPA1A.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HSPA1B.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HSPA1B.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HSPA1L.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HSPA1L.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HLA-DQA2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/HLA-DQA2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/GSTO1.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/GSTO1.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/NT5C2.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/NT5C2.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/FGF7.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/FGF7.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/CTSH.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/CTSH.pqtls
/work/long_lab/qli/Proteomics/method/smr-1.3.1-linux-x86_64/smr-1.3.1 --eqtl-flist /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/MIA.list --make-besd --out /work/long_lab/qli/Proteomics/SMR/gwas_pqtls_rs50k_refine/Lung/MIA.pqtls
