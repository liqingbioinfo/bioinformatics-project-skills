# PLINK command notes (2024)

Earlier (2024) command notes: vcftools/bcftools filtering (SNPs, MAF > 0.005, HWE 1e-6, biallelic, R² > 0.3), VCF → PLINK 1.9, LD pruning + PCA, rsID extraction, an abandoned tped-based liftover approach (with the reason), PLINK2 `--glm` and LDSC examples. Lines start with `>>` as a prompt marker, so this is not a runnable script. Provenance: Qing Li.

```bash
## Plink1.9 vcf to bed
## VCF merge to be genotype from 22 chromosomes
##ref: https://github.com/broadinstitute/gtex-pipeline/blob/master/genotype/compute_genotype_pcs.py
##Last edit: July 24 2024
## Fomart:  https://zzz.bwh.harvard.edu/plink/data.shtml#ped



>> seq 1 22 | parallel /nobackup/sbcs/liq17/biosoft/vcftools_0.1.13/bin/vcftools --gzvcf ../chr{}.dose.vcf.gz --remove-indels --maf 0.005 --min-alleles 2 --max-alleles 2 --hwe 0.000001 --recode --recode-INFO-all --out chr{}.dose.filter

>> seq 1 22 | parallel /nobackup/sbcs/liq17/biosoft/bcftools/bcftools view -i 'INFO/R2 >0.3' chr{}.dose.filter.recode.vcf > chr{}.dose.filter.R03.vcf
/nobackup/sbcs/liq17/biosoft/bcftools/bcftools view -i 'INFO/R2 >0.3' chr1.dose.filter.recode.vcf > chr1.dose.filter.recode.R03.vcf

>> /nobackup/sbcs/liq17/biosoft/bcftools/bcftools concat chr{1..22}.dose.filter.recode.R03.vcf.gz -Oz -o  chr1_22.dose.filter.recode.R03.vcf.gz

>> /nobackup/sbcs/liq17/biosoft/plink --vcf ./chr1_22.dose.filter.recode.R03.vcf.gz --double-id --keep-allele-order --make-bed --out chr1_22.dose.filter.recode.R03

##Prune variants in LD for PC
out_prefix="chr1_22.dose.filter.recode.R03"
>> /nobackup/sbcs/liq17/biosoft/plink --bfile ${out_prefix} --rm-dup list --out duplicates
>> /nobackup/sbcs/liq17/biosoft/plink --bfile ${out_prefix} --rm-dup force-first --make-bed --keep-allele-order --out ${out_prefix}.nodup
>> /nobackup/sbcs/liq17/biosoft/plink --bfile ${out_prefix}.nodup --indep-pairwise 50 5 0.2 --out ${out_prefix}.nodup
>> /nobackup/sbcs/liq17/biosoft/plink --bfile ${out_prefix}.nodup --extract ${out_prefix}.nodup.prune.in --out ${out_prefix}.nodup.pruned --keep-allele-order --make-bed
>> /nobackup/sbcs/liq17/biosoft/plink --bfile ${out_prefix}.nodup.pruned --pca --out ${out_prefix}.nodup.pruned

##Extract variants have rsids from ${out_prefix}.nodup
>> /nobackup/sbcs/liq17/biosoft/plink --noweb --bfile ${out_prefix}.nodup --extract extract_fromhg19bim.txt --keep-allele-order --make-bed --out chr1_22.dose.filter.recode.R03.rs
##Use annovar to change SNP in chr1_22.dose.filter.recode.R03.rs from chr:pos to rsids
##Generate gt.gt files [no need of LD prune]
>> /nobackup/sbcs/liq17/biosoft/plink --noweb --bfile chr1_22.dose.filter.recode.R03.rs --chr 1 --recode A-transpose --out chr1_22.dose.filter.recode.R03.rs.1


#######Abandon!! Approach 1: bfile -> tfile -> modifile tfile genotype [pos/ID] -> bfile [Not work! Duplicates rs impedes the convert from tfiles to bfiles]
## prepare bed/bim/fam files per chromosome
## bed/bim/fam to tped/tfam in order to change from hg19 to hg38
## >> /nobackup/sbcs/liq17/biosoft/plink --bfile chr1_22.dose.filter.recode.R03 --recode --transpose --keep-allele-order --out chr1_22.dose.filter.recode.R03
## replacing ID with rs and also liftover position from hg19 to hg38
## covert tped tfam to bfile
#The 2 1 part of the --a1-allele option indicates the columns for SNP ID and allele respectively in the allele file.
##/nobackup/sbcs/liq17/biosoft/plink --noweb --tfile chr1_22.dose.filter.recode.R03.hg38 --make-bed --a1-allele chr1_22.dose.filter.recode.R03.hg38.allele1.txt 2 1 --out chr1_22.dose.filter.recode.R03.hg38
#head -n 1 *.raw: FID IID PAT MAT SEX PHENOTYPE rs572506247_G rs183899617_A rs201645110_T rs146550602_C rs3115853_G rs2286139_C rs2977608_A rs2977612_T rs6594026_T
#the header line for .raw files only names the counted alleles (A1)
##/nobackup/sbcs/liq17/biosoft/plink --noweb --bfile chr1_22.dose.filter.recode.R03.hg38 --chr 1 --recode A-transpose --out chr1_22.dose.filter.recode.R03.hg38.1
########Abandon!!


##Plink2 glm
/nobackup/sbcs/liq17/biosoft/plink2 --pfile  ../MEGA4_chr9 --glm no-firth hide-covar omit-ref --pheno MEGA4_pheno_set1.txt --pheno-col-nums 10 --covar MEGA4_pheno_set1.txt --covar-name Sex,Age,PC1,PC2,PC3,PC4,PC5 --covar-variance-standardize --maf 0.01 --out set1_chr9

seq 1 22 | parallel "/home/ec2-user/project/biosoft/plink2 --pfile  ../MEGA4_chr{} --glm no-firth hide-covar omit-ref --pheno MEGA4_pheno_set1.txt --pheno-col-nums 10 --covar MEGA4_pheno_set1.txt --covar-name Sex,Age,PC1,PC2,PC3,PC4,PC5 --covar-variance-standardize --min-af 0.01 --out set1_chr{}"


## Add rs numbers
./biosoft/annovar/annotate_variation.pl set2_Pheno.4annova.txt ./biosoft/annovar/humandb/ -filter -build hg19 -dbtype avsnp150

./biosoft/ldsc/ldsc.py --h2 set1_Pheno.ldsc.txt --ref-ld-chr ./AlkesPriceGroup/eur_w_ld_chr/ --out set1_Pheno.ldsc --w-ld-chr ./AlkesPriceGroup/eur_w_ld_chr/ 

```
