#!/bin/bash

in_prefix="GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.SHAPEIT2_phased"
out_prefix="gtexV8_WGS_EUR_blood_genotype_PASS"

./TFTWAS_WORKSHOP/src/plink19/plink --vcf ${in_prefix}.vcf.gz --biallelic-only strict --output-chr chrM --keep-allele-order --maf 0.01 --geno 0.01 --mind 0.1 --hwe 1e-6 --make-bed –out ${out_prefix}.maf001

#Generate traw files which contains genotype 0/1/2. Traw files can be wrote into gt.gt files
./TFTWAS_WORKSHOP/src/plink19/plink --bfile ${out_prefix}.maf001 --chr 1 --recode A-transpose --out ${out_prefix}.maf001
