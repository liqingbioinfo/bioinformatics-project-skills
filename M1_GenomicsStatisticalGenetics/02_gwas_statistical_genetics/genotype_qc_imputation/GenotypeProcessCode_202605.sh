############################
#### Part 1: VCF Filter ####
############################
# bcftools advantages:
#   - keeps all positions; missing shown as "./.:.:.:."
#   - handles mixed ID formats (rs vs chr:pos:ref:alt) across cohorts

BCFTOOLS=/nobackup/sbcs/liq17/biosoft/bcftools/bcftools
PLINK2=/nobackup/sbcs/liq17/biosoft/plink2

# ── 1.1 VUMC: filter + extract samples ───────────────────────────────────────
for i in {1..22}; do
    ${BCFTOOLS} index chr${i}.dose.vcf.gz
done

seq 1 22 | parallel "${BCFTOOLS} view \
  -i 'R2>.3 & MAF>.001' --types snps -m 2 -M 2 \
  -Oz chr{}.dose.vcf.gz \
  -o chr{}.R03.MAF0001.dose.vcf.gz"

seq 1 22 | parallel "${BCFTOOLS} view \
  -S 59samples.txt \
  -Oz ../processed_VUMC/chr{}.R03.MAF0001.dose.vcf.gz \
  -o chr{}.R03.MAF0001.dose.59samples.vcf.gz"

# ── 1.2 UVA cohorts: set ID, filter, split by chr ────────────────────────────
# cohorts with missing IDs need chr:pos:ref:alt as ID before filtering
for vcf_name in CNIO2024_TOPMed_xingyi_retrieval RISKS_2020_TOPMed_miss_xingyi; do
    ${BCFTOOLS} index ${vcf_name}.vcf.gz
    ${BCFTOOLS} annotate --set-id '%CHROM:%POS:%REF:%ALT' \
      -Oz -o ${vcf_name}_ID.vcf.gz ${vcf_name}.vcf.gz
    ${BCFTOOLS} index ${vcf_name}_ID.vcf.gz
done

# filter + split per chr (repeat for each vcf_name)
for vcf_name in \
    CORECT_2020_TOPMed_xingyi \
    FIGI_2020_TOPMed_xingyi \
    RISKS_2020_TOPMed_xingyi \
    RISKS_2020_TOPMed_miss_xingyi_ID \
    CNIO2024_TOPMed_xingyi \
    CNIO2024_TOPMed_xingyi_retrieval_ID; do

    mkdir -p ${vcf_name}_1_22
    seq 1 22 | parallel "${BCFTOOLS} view \
      -i 'R2>.3 & MAF>.001' --types snps -m 2 -M 2 \
      --regions chr{} \
      -Oz -o ${vcf_name}_1_22/${vcf_name}_chr{}.R03.MAF0001.vcf.gz \
      ./${vcf_name}.vcf.gz"
done

# ── 1.3 Merge 7 cohorts per chr ──────────────────────────────────────────────
for file in *.vcf.gz; do ${BCFTOOLS} index $file; done

cd processed_merge_5vcfs
seq 1 22 | parallel "${BCFTOOLS} merge \
  -Oz -o CRC_Pro_v2.chr{}.R03.MAF0001.vcf.gz \
  ../processed_VUMC_59samples/chr{}.R03.MAF0001.dose.59samples.vcf.gz \
  ../CORECT_2020_TOPMed_xingyi_1_22/CORECT_2020_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
  ../FIGI_2020_TOPMed_xingyi_1_22/FIGI_2020_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
  ../RISKS_2020_TOPMed_xingyi_1_22/RISKS_2020_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
  ../RISKS_2020_TOPMed_miss_xingyi_ID_1_22/RISKS_2020_TOPMed_miss_xingyi_ID_chr{}.R03.MAF0001.vcf.gz \
  ../CNIO2024_TOPMed_xingyi_1_22/CNIO2024_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
  ../CNIO2024_TOPMed_xingyi_retrieval_ID_1_22/CNIO2024_TOPMed_xingyi_retrieval_ID_chr{}.R03.MAF0001.vcf.gz"

# ── 1.4 Extract target samples ───────────────────────────────────────────────
seq 1 22 | parallel "${BCFTOOLS} view \
  -S 323samples.txt --max-alleles 2 \
  -Oz CRC_Pro_v2.chr{}.R03.MAF0001.vcf.gz \
  -o CRC_Pro_v2_E323.chr{}.R03.MAF0001.vcf.gz"

# ── 1.5 Remove duplicates (bcftools) ─────────────────────────────────────────
cd nodup
seq 1 22 | parallel "${BCFTOOLS} norm \
  --rm-dup snps \
  -Oz ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.vcf.gz \
  -o CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz"

# ── Verify genotype at a specific position ────────────────────────────────────
${BCFTOOLS} query \
  -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t[%SAMPLE\t%GT\t%DS\t%HDS\t%GP\n]' \
  -i 'CHROM=="chr10" && POS==48883 && REF=="G" && ALT=="A"' \
  -s SAMPLE_ID input.vcf.gz


############################
#### Part 2a: bfile QC  ####
############################
# VCF → bed → rm-dup → QC → traw + LD prune + PCA

# ── 2a.1 VCF → bed ───────────────────────────────────────────────────────────
seq 1 22 | parallel "${PLINK2} \
  --vcf ../CRC_Pro_v2.chr{}.R03.MAF0001.vcf.gz \
  --make-bed --max-alleles 2 --output-chr chrM \
  --out CRC_Pro_v2.chr{}"

# ── 2a.2 Remove duplicates ───────────────────────────────────────────────────
seq 1 22 | parallel "${PLINK2} \
  --bfile CRC_Pro_v2.chr{} \
  --rm-dup force-first --make-bed \
  --out CRC_Pro_v2.chr{}.nodup"

# ── 2a.3 QC filter ───────────────────────────────────────────────────────────
# MAF 0.01 ref: https://www.nature.com/articles/s41588-022-01248-z
seq 1 22 | parallel "${PLINK2} \
  --bfile CRC_Pro_v2.chr{}.nodup \
  --maf 0.01 --geno 0.01 --hwe 1e-6 \
  --make-bed --out CRC_Pro_v2.chr{}.nodup.maf001"

# ── 2a.4 Export traw (COUNTED = effect allele) ───────────────────────────────
# Note: REF/REF=2, ALT/REF=1, ALT/ALT=0 → in R: gt = 2 - traw
seq 1 22 | parallel "${PLINK2} \
  --bfile CRC_Pro_v2.chr{}.nodup.maf001 \
  --recode A-transpose \
  --out CRC_Pro_v2.chr{}.nodup.maf001"

# ── 2a.5 LD prune → sorted pgen → bed → merge → PCA ─────────────────────────
cd genotype_pca
seq 1 22 | parallel "${PLINK2} \
  --bfile ../CRC_Pro_v2.chr{}.nodup.maf001 \
  --indep-pairwise 200 100 0.1 \
  --out CRC_Pro_v2.chr{}.nodup.maf001.ld01"

# pgen first (required by --sort-vars), then convert to bed
seq 1 22 | parallel "${PLINK2} \
  --bfile ../CRC_Pro_v2.chr{}.nodup.maf001 \
  --extract CRC_Pro_v2.chr{}.nodup.maf001.ld01.prune.in \
  --output-chr chrM --sort-vars --make-pgen \
  --out CRC_Pro_v2.chr{}.nodup.maf001.ld01"

seq 1 22 | parallel "${PLINK2} \
  --pfile CRC_Pro_v2.chr{}.nodup.maf001.ld01 \
  --output-chr chrM --make-bed \
  --out CRC_Pro_v2.chr{}.nodup.maf001.ld01"

# merge chr1-22 + PCA
${PLINK2} --bfile CRC_Pro_v2.chr1.nodup.maf001.ld01 \
  --pmerge-list merge_list.txt --make-bed \
  --out CRC_Pro_v2.chr1_22.nodup.maf001.ld01

${PLINK2} --bfile CRC_Pro_v2.chr1_22.nodup.maf001.ld01 \
  --pca --out CRC_Pro_v2.chr1_22.nodup.maf001.ld01.pca


############################
#### Part 2b: pgen QC   ####
############################
# VCF → pgen → rm-dup → QC → dosage traw + LD prune + PCA

# ── 2b.1 VCF → pgen ──────────────────────────────────────────────────────────
seq 1 22 | parallel "${PLINK2} \
  --vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz \
  --make-pgen --max-alleles 2 --output-chr chrM \
  --out CRC_Pro_v2_E323.chr{}"

# ── 2b.2 QC filter ───────────────────────────────────────────────────────────
seq 1 22 | parallel "${PLINK2} \
  --pfile CRC_Pro_v2_E323.chr{} \
  --snps-only just-acgt --maf 0.01 --geno 0.01 --hwe 1e-6 \
  --make-pgen --out CRC_Pro_v2_E323.chr{}.maf001"

# ── 2b.3 Extract effect allele + export GT traw ──────────────────────────────
# extract ALT allele as effect allele from pvar
seq 1 22 | parallel "grep -v '#' CRC_Pro_v2_E323.chr{}.maf001.pvar | \
  awk -v OFS=' ' '{print \$3, \$5}' > CRC_Pro_v2_E323.chr{}.effect_allele"

# GT traw (hard genotype)
seq 1 22 | parallel "${PLINK2} \
  --vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz \
  --extract CRC_Pro_v2_E323.chr{}.effect_allele \
  --ref-allele force CRC_Pro_v2_E323.chr{}.effect_allele 2 1 \
  --snps-only just-acgt --maf 0.01 --hwe 1e-6 --geno 0.01 \
  --export A-transpose \
  --out CRC_Pro_v2_E323.chr{}.GT"

# dosage traw (DS field; use same variant list as GT for consistency)
seq 1 22 | parallel "${PLINK2} \
  --vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz dosage=DS \
  --extract CRC_Pro_v2_E323.chr{}.GT.traw.variants \
  --ref-allele force CRC_Pro_v2_E323.chr{}.effect_allele 2 1 \
  --snps-only just-acgt \
  --export A-transpose \
  --out CRC_Pro_v2_E323.chr{}.dosage"
# Note: --geno removes many more variants in dosage than GT mode

# ── 2b.4 LD prune → merge → PCA ──────────────────────────────────────────────
cd genotype_pcs
seq 1 22 | parallel "${PLINK2} \
  --pfile ../CRC_Pro_v2_E323.chr{} \
  --indep-pairwise 200 100 0.1 \
  --out CRC_Pro_v2_E323.chr{}.ld01"

seq 1 22 | parallel "${PLINK2} \
  --pfile ../CRC_Pro_v2_E323.chr{} \
  --extract CRC_Pro_v2_E323.chr{}.ld01.prune.in \
  --output-chr chrM --sort-vars --make-pgen \
  --out CRC_Pro_v2_E323.chr{}.ld01"

${PLINK2} --pfile CRC_Pro_v2_E323.chr1.ld01 \
  --pmerge-list merge_list.txt --make-pgen \
  --out CRC_Pro_v2_E323.chr1_22.ld01

${PLINK2} --pfile CRC_Pro_v2_E323.chr1_22.ld01 \
  --pca --out CRC_Pro_v2_E323.chr1_22.ld01.pca

# ── 2b.5 Merge chr1-22 → bed → update rsID ───────────────────────────────────
${PLINK2} --pfile ../CRC_Pro_v2_E323.chr1 \
  --pmerge-list merge_list.txt --make-pgen \
  --out CRC_Pro_v2_E323.chr1_22

${PLINK2} --pfile CRC_Pro_v2_E323.chr1_22 \
  --make-bed --keep-allele-order \
  --out CRC_Pro_v2_E323.chr1_22

# update variant ID: rs12345;chr1:100:A:G → rs12345
awk '{ split($2,a,";"); print a[1], $2 }' CRC_Pro_v2_E323.chr1_22.bim \
  > CRC_Pro_v2_E323.chr1_22.rs

${PLINK2} --bfile CRC_Pro_v2_E323.chr1_22 \
  --update-name CRC_Pro_v2_E323.chr1_22.rs 1 2 \
  --make-bed --keep-allele-order \
  --out CRC_Pro_v2_E323.chr1_22.rs

# check duplicates
${PLINK2} --bfile CRC_Pro_v2_E323.chr1_22.rs --rm-dup list --out duplicates


############################
#### Check missing stats ####
############################

cd missing_stats
seq 1 22 | parallel "${PLINK2} \
  --vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz \
  --missing --out missing_stats.chr{}"
