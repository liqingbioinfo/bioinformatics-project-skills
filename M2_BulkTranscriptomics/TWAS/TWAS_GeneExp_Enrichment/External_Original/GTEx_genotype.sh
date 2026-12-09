# 02-16-2023

#split GTEx genotype files into 22 chrome
# filter VCF: 
# - SNP only
# - MAF > 0.005
# - pHWE > 1E-06
# - biallelic SNP
# - imputation quality R2 > 0.3 

vcf_in="GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.vcf.gz"
vcf_out_stem="gtex_838"

#Build index
/work/long_lab/qli/biosoft/tabix-0.2.6/tabix -p vcf ${vcf_in}

#Split into 22 chr
seq 1 22| parallel /work/long_lab/qli/biosoft/bcftools/bcftools view GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.vcf.gz --regions chr{} -o gtex_838_{}.vcf.gz -Oz
seq 1 22| parallel /work/long_lab/qli/biosoft/tabix-0.2.6/tabix -p vcf gtex_838_{}.vcf.gz
seq 1 22| parallel /work/long_lab/qli/biosoft/vcftools_0.1.13/cpp/vcftools --gzvcf gtex_838_{}.vcf.gz --remove-indels --maf 0.005 --min-alleles 2 --max-alleles 2 --hwe 0.000001 --recode --recode-INFO-all --out gtex_838_{}.dose.filter
#seq 1 22| parallel /work/long_lab/qli/biosoft/bcftools/bcftools view -i 'INFO/R2 >0.3' gtex_838_{}.dose.filter.recode.vcf > gtex_838_{}.dose.filter.R03.vcf
#seq 1 22| parallel rm {}.dose.filter.recode.vcf

#Transform to bed/bim/fam files
grep "#CHROM" gtex_838_22.dose.filter.recode.vcf |sed 's/\tQUAL\tFILTER\tINFO\tFORMAT//'|sed 's/#CHROM/CHROM/' > vcf.head
seq 1 22| parallel /work/long_lab/qli/biosoft/plink --vcf gtex_838_{}.dose.filter.recode.vcf --make-bed --out ./plink/gtex_838_{}.dose.filter.recode

#Transform to gt files
seq 1 22 | parallel -j 22 'sed -i "s/ /\\t/g" gtex_838_{}.dose.filter.recode.vcf'
seq 1 22| parallel -j 22 '/work/long_lab/qli/biosoft/bcftools/bcftools query -f "%CHROM\t%POS\t%ID\t%REF\t%ALT\t[%GT\t]\n" gtex_838_{}.dose.filter.recode.vcf > {}.gt.gt.tmp'

for chr in {1..4}
do
perl -F"\t" -lane 'my @new= map {if($_=~/(\d)\/(\d)/){$1+$2}} @F[5..842];$new=join("\t",@new);$info=join("\t",@F[0..4]);print "$info\t$new"' $chr.gt.gt.tmp > $chr.gt.gt
done

#python
for i in range(2,23):
    gt=pd.read_csv("/work/long_lab/qli/GTEx_V8/geno/20240212/1.gt.gt",sep="\t",header=None)
    anno_df = gt.iloc[:,2].str.split("_",expand=True)
    anno_df.columns=["chr","pos1","ref","alt","build"]
    anno_df["pos2"]=anno_df["pos1"]
    anno_df[["chr","pos1","pos2","ref","alt"]].to_csv("/work/long_lab/qli/GTEx_V8/geno/20240212/annotation/"+str(i)+".anno.txt",index=False,sep="\t",header=False)

seq 2 22| parallel /work/long_lab/qli/biosoft/annovar/annotate_variation.pl {}.anno.txt /work/long_lab/qli/biosoft/annovar/humandb/ -filter -build hg38 -dbtype avsnp150