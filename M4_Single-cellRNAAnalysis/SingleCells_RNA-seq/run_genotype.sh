# 02-16-2023
chr=$1
# index
tabix -p vcf /home/ec2-user/project1/chenzs/UVA_CRC_RNA-seq/genotype/genotype/${chr}.dose.vcf.gz

# filter VCF: 
# - SNP only
# - MAF > 0.005
# - pHWE > 1E-06
# - biallelic SNP
# - imputation quality R2 > 0.3 

vcftools --gzvcf /home/ec2-user/project1/chenzs/UVA_CRC_RNA-seq/genotype/genotype/${chr}.dose.vcf.gz --remove-indels --maf 0.005 --min-alleles 2 --max-alleles 2 --hwe 0.000001 --recode --recode-INFO-all --out ${chr}.dose.filter

bcftools view -i 'INFO/R2 >0.3' ${chr}.dose.filter.recode.vcf > ${chr}.dose.filter.R03.vcf

rm ${chr}.dose.filter.recode.vcf
