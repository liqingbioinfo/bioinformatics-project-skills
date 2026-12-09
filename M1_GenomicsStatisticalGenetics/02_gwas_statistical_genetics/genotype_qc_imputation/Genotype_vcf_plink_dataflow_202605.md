# Genotype processing data flow (2026-05 notes)

Annotated data-flow notes for the 2026-05 genotype processing (VCF → rsID annotation → hg19→hg38 liftover → PLINK2 QC → traw, LD pruning and PCA). Reference notes, not a runnable script; the runnable version is `run_genotype_qc.sh`. Provenance: Qing Li.

```bash
#!/bin/bash
########################################
####Approach (Active), vcf 格式 annot ###
########################################

# GTEx, start from all sample vcf and metadata file, prepare sample_sheet file (e.g. CRCN284.txt)

bcftools view -S CRCN284.txt -O z -o GTEx_CRCN284.vcf.gz GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.SHAPEIT2_phased.vcf.gz


chr${i}.dose.filter.recode.R03.vcf.gz
        │
        │  zcat chr${i}.dose.filter.recode.R03.vcf.gz | \
        │  bgzip > chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
        │  bcftools index -t chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
        ▼
chr${i}.dose.filter.recode.R03.bgzip.vcf.gz + .tbi
        │
        │  bcftools annotate -a dbsnp.vcf.gz -c ID  
        ▼
chr${i}.dose.filter.recode.R03.bgzip.hg19.rs.vcf.gz
        │
        │  pyliftover: hg19 → hg38 (rewrite CHROM + POS). Python function: process_chrom()
        ▼
chr${i}.dose.filter.recode.R03.bgzip.hg38.rs.vcf.gz
        │
        │  plink2 --vcf ... --make-pgen --out
        │  plink2 --pfile ... --export Atraw --out
        ▼
chr${i}.pgen / .pvar / .psam
chr${i}.traw  (hg38 coords, rsIDs)
        │
        │  rename samples
        ▼
chr${i}.traw  (hg38 coords, rsIDs, renamed_samples)  # Note: REF/REF=2, ALT/REF=1, ALT/ALT=0, Switch in R: traw = 2 - traw

import gzip
from pathlib import Path
from pyliftover import LiftOver
from multiprocessing import Pool
HG19_DIR = Path("/data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg19/annot_with_hg19")
HG38_DIR = Path("/data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg38")
def process_chrom(chrom):
    lo = LiftOver('hg19', 'hg38')
    in_vcf  = HG19_DIR / f"chr{chrom}.dose.filter.recode.R03.bgzip.hg19.rs.vcf.gz"
    out_vcf = HG38_DIR / f"chr{chrom}.dose.filter.recode.R03.bgzip.hg38.rs.vcf"
    skipped = 0
    written = 0
    with gzip.open(in_vcf, "rt") as fr, open(out_vcf, "w") as fw:
        for line in fr:
            if line.startswith("#"):
                fw.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            chrom_field, hg19_pos = fields[0], int(fields[1])
            result = lo.convert_coordinate(f"chr{chrom_field}", hg19_pos)
            if result:
                fields[1] = str(int(result[0][1]))
                fw.write("\t".join(fields) + "\n")
                written += 1
            else:
                print(f"[WARN] liftover failed: {chrom_field}:{hg19_pos}")
                skipped += 1
    print(f"[chr{chrom}] written={written}, skipped={skipped}")
    return chrom, written, skipped
for i in range(3,23):
    process_chrom(i)
	
#######################################################
####Approach (Active), 其他格式（GWAS SS, PLINK ） annot###
#######################################################



#########################
####Approach (Decay) ####
#########################
chr${i}.dose.filter.recode.R03.vcf.gz
        │
        │  zcat chr${i}.dose.filter.recode.R03.vcf.gz | \
        │  bgzip > chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
        │  bcftools index -t chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
        ▼
chr${i}.dose.filter.recode.R03.bgzip.vcf.gz + .tbi
        │
        │  plink2 --pfile ... --make-bed
        ▼
chr${i}.bed / .bim / .fam
        │
        │  ANNOVAR: chr:pos → rsID
        ▼
chr${i}.bed / .bim / .fam  (rsID annotated)
        │
        │  plink2 --export Atraw
        ▼
chr${i}.traw
        │
        │  pyliftover: hg19 → hg38 (per-row coord update)
        ▼
chr${i}.traw  (hg38 coords)


###################
####VCF to pgen ###
###################
# 原始 VCF (gzip)
chr${i}.dose.filter.recode.R03.vcf.gz
        │
        │  zcat chr${i}.dose.filter.recode.R03.vcf.gz | \
        │  bgzip > chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
        │  bcftools index -t chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
        ▼
chr${i}.dose.filter.recode.R03.bgzip.vcf.gz  +  .tbi.  ###(Note: ID in the format of chr_num:pos, 1:9999)###
        │
        │  bcftools annotate \
        │    -a /data/l2_bioinfo1/liq17/ref/NCBI/dbsnp_157/GCF_000001405.25.chrnum.gz \
        │    -c ID \
        │    -O z \
        │    -o /annot_with_hg19/chr${i}.dose.filter.recode.R03.bgzip.hg19.vcf.gz \
        │    chr${i}.dose.filter.recode.R03.bgzip.vcf.gz
        │  bcftools index -t chr${i}.rs.vcf.gz
        ▼
chr${i}.dose.filter.recode.R03.rs.vcf.gz  +  .tbi
        │
        │  plink2 \
        │    --vcf chr${i}.dose.filter.recode.R03.rs.vcf.gz dosage=DS \
        │    --make-pgen \
        │    --out chr${i}.dose.filter.recode.R03.rs
        ▼
chr${i}.dose.filter.recode.R03.rs.{pgen, pvar, psam}

###################
#### QC & Filter ##
###################
chr${i}.dose.filter.recode.R03.rs.{pgen, pvar, psam}
        │
        │  plink2 --pfile chr${i} \
        │    --rm-dup force-first \
        │    --maf 0.01 --geno 0.01 --hwe 1e-6 \
        │    --make-pgen --out chr${i}.nodup.maf001
        ▼
chr${i}.nodup.maf001.{pgen, pvar, psam}


###################
#### LD Prune  ####
#### + PCA     ####
###################
chr${i}.nodup.maf001.{pgen, pvar, psam}
        │
        │  # step 1: LD pruning (per chr)
        │  plink2 --pfile chr${i}.nodup.maf001 \
        │    --indep-pairwise 200 100 0.1 \
        │    --out chr${i}.nodup.maf001.ld01
        │
        │  # step 2: pgen (sorted) → bed
        │  plink2 --pfile chr${i}.nodup.maf001 \
        │    --extract chr${i}.nodup.maf001.ld01.prune.in \
        │    --sort-vars --make-pgen \
        │    --out chr${i}.nodup.maf001.ld01
        │  plink2 --pfile chr${i}.nodup.maf001.ld01 \
        │    --make-bed --out chr${i}.nodup.maf001.ld01
        ▼
chr${i}.nodup.maf001.ld01.{bed, bim, fam}  (per chr)
        │
        │  # step 3: merge chr1-22
        │  for CHR in {2..22}; do
        │    echo "chr${CHR}.nodup.maf001.ld01" >> merge_list.txt
        │  done
        │  plink2 --bfile chr1.nodup.maf001.ld01 \
        │    --pmerge-list merge_list.txt \
        │    --make-bed --out chr1_22.nodup.maf001.ld01
        ▼
chr1_22.nodup.maf001.ld01.{bed, bim, fam}
        │
        │  plink2 --bfile chr1_22.nodup.maf001.ld01 \
        │    --pca --out chr1_22.nodup.maf001.ld01.pca
        ▼
chr1_22.nodup.maf001.ld01.pca.{eigenvec, eigenval}


###################
#### Export traw ##
###################
chr${i}.nodup.maf001.{pgen, pvar, psam}
        │
        │  plink2 --pfile chr${i}.nodup.maf001 \
        │    --export A-transpose \
        │    --out chr${i}.nodup.maf001
        ▼
chr${i}.nodup.maf001.traw
# Note: REF/REF=2, ALT/REF=1, ALT/ALT=0
# Switch in R: traw = 2 - traw

##*********************************************************************##
############################
#### Module 1: VCF Filter ##
############################

原始 VCF (per chr, gzip)
chr${i}.dose.vcf.gz
        │
        │  # index
        │  for i in {1..22}; do bcftools index chr${i}.dose.vcf.gz; done
        │
        │  # filter: R2>0.3, MAF>0.001, SNPs only, biallelic
        │  seq 1 22 | parallel "bcftools view \
        │    -i 'R2>.3 & MAF>.001' \
        │    --types snps -m 2 -M 2 \
        │    -Oz chr{}.dose.vcf.gz \
        │    -o chr{}.dose.filter.R03.MAF0001.vcf.gz"
        ▼
chr${i}.dose.filter.R03.MAF0001.vcf.gz


####################################
#### Module 2: Extract Samples  ####
####################################

chr${i}.dose.filter.R03.MAF0001.vcf.gz
        │
        │  seq 1 22 | parallel "bcftools view \
        │    -S samples.txt \
        │    --types snps -m 2 -M 2 \
        │    -Oz chr{}.dose.filter.R03.MAF0001.vcf.gz \
        │    -o chr{}.dose.filter.R03.MAF0001.samples.vcf.gz"
        ▼
chr${i}.dose.filter.R03.MAF0001.samples.vcf.gz


####################################
#### Module 3: Merge Multi-cohort ##
####################################

# cohorts: VUMC, CORECT, FIGI, RISKS, CNIO
        │
        │  # index all
        │  for file in *.vcf.gz; do bcftools index $file; done
        │
        │  # merge per chr (bcftools handles rs vs chr:pos:ref:alt)
        │  seq 1 22 | parallel "bcftools merge \
        │    -Oz -o merged.chr{}.vcf.gz \
        │    VUMC/chr{}.vcf.gz \
        │    CORECT/chr{}.vcf.gz \
        │    FIGI/chr{}.vcf.gz \
        │    RISKS/chr{}.vcf.gz \
        │    CNIO/chr{}.vcf.gz"
        ▼
merged.chr${i}.vcf.gz
# Note: missing positions shown as "./.:.:.:."


####################################
#### Module 4: rsID Annotation  ####
####################################

merged.chr${i}.vcf.gz
        │
        │  # step 1: gzip → bgzip (bcftools requires bgzip)
        │  zcat merged.chr${i}.vcf.gz | bgzip > merged.chr${i}.bgzip.vcf.gz
        │  bcftools index -t merged.chr${i}.bgzip.vcf.gz
        │
        │  # step 2: annotate rsID from dbSNP157 hg38
        │  seq 1 22 | parallel "bcftools annotate \
        │    --rename-chrs chr_name_conv.txt \   # 1,2.. → NC_000001.11..
        │    -a GCF_000001405.40.bgzip.gz \      # dbSNP157 (bgzip + .tbi)
        │    -c ID \                             # update ID → rsID
        │    -Oz -o merged.chr{}.rs.vcf.gz \
        │    merged.chr{}.bgzip.vcf.gz"
        │  bcftools index -t merged.chr${i}.rs.vcf.gz
        ▼
merged.chr${i}.rs.vcf.gz + .tbi


####################################
#### Module 5: VCF → pgen/bed  ####
####################################

merged.chr${i}.rs.vcf.gz
        │
        │  # VCF → bed
        │  seq 1 22 | parallel "plink2 \
        │    --vcf merged.chr{}.rs.vcf.gz \
        │    --make-bed --max-alleles 2 \
        │    --output-chr chrM \
        │    --out merged.chr{}"
        │
        │  # remove duplicates
        │  seq 1 22 | parallel "plink2 \
        │    --bfile merged.chr{} \
        │    --rm-dup force-first \
        │    --make-bed --out merged.chr{}.nodup"
        │
        │  # QC filter
        │  seq 1 22 | parallel "plink2 \
        │    --bfile merged.chr{}.nodup \
        │    --maf 0.01 --geno 0.01 --hwe 1e-6 \
        │    --make-bed --out merged.chr{}.nodup.maf001"
        ▼
merged.chr${i}.nodup.maf001.{bed, bim, fam}

        │
        │  # export traw (variants × samples, COUNTED = effect allele)
        │  seq 1 22 | parallel "plink2 \
        │    --bfile merged.chr{}.nodup.maf001 \
        │    --export A-transpose \
        │    --out merged.chr{}.nodup.maf001"
        ▼
merged.chr${i}.nodup.maf001.traw
# Note: REF/REF=2, ALT/REF=1, ALT/ALT=0 → in R: gt = 2 - traw


####################################
#### Module 6: LD Prune + PCA  ####
####################################

merged.chr${i}.nodup.maf001.{bed, bim, fam}
        │
        │  # LD pruning per chr
        │  seq 1 22 | parallel "plink2 \
        │    --bfile merged.chr{}.nodup.maf001 \
        │    --indep-pairwise 200 100 0.1 \
        │    --out merged.chr{}.nodup.maf001.ld01"
        │
        │  # extract pruned → sorted pgen → bed
        │  seq 1 22 | parallel "plink2 \
        │    --bfile merged.chr{}.nodup.maf001 \
        │    --extract merged.chr{}.nodup.maf001.ld01.prune.in \
        │    --sort-vars --make-pgen \
        │    --out merged.chr{}.nodup.maf001.ld01"
        │  seq 1 22 | parallel "plink2 \
        │    --pfile merged.chr{}.nodup.maf001.ld01 \
        │    --make-bed --out merged.chr{}.nodup.maf001.ld01"
        │
        │  # merge chr1-22
        │  for i in {2..22}; do
        │    echo "merged.chr${i}.nodup.maf001.ld01" >> merge_list.txt
        │  done
        │  plink2 --bfile merged.chr1.nodup.maf001.ld01 \
        │    --pmerge-list merge_list.txt \
        │    --make-bed --out merged.chr1_22.nodup.maf001.ld01
        │
        │  # PCA
        │  plink2 --bfile merged.chr1_22.nodup.maf001.ld01 \
        │    --pca --out merged.chr1_22.nodup.maf001.ld01.pca
        ▼
merged.chr1_22.nodup.maf001.ld01.pca.{eigenvec, eigenval}



```
