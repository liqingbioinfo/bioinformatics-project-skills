#!/bin/bash
#SBATCH --job-name=annotate_rs
#SBATCH --array=1-22
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/annotate_rs_%a.out
#SBATCH --error=logs/annotate_rs_%a.err

module load bcftools

i=${SLURM_ARRAY_TASK_ID}
DBSNP=/data/l2_bioinfo1/liq17/ref/NCBI/dbsnp_157/GCF_000001405.25.chrnum.gz

bcftools annotate \
  -a ${DBSNP} \
  -c ID \
  --threads 4 \
  -O z \
  -o /data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg19/annot_with_hg19/chr${i}.dose.filter.recode.R03.bgzip.hg19.rs.vcf.gz \
  /data/l2_bioinfo1/liq17/MethExp/Meth_UVA/SNPsImputation2019/plink/hg19/chr${i}.dose.filter.recode.R03.bgzip.vcf.gz

bcftools index -t chr${i}.dose.filter.recode.R03.bgzip.hg19.rs.vcf.gz

# verify
echo "=== chr${i} ==="
bcftools view -H chr${i}.dose.filter.recode.R03.bgzip.hg19.rs.vcf.gz | awk '{print $3}' | \
  awk 'BEGIN{rs=0;dot=0;other=0}
       /^rs/{rs++} /^\./  {dot++} !/^rs/&&!/^\./  {other++}
       END{print "rsID:", rs, "| no_match:", dot, "| other:", other}'
