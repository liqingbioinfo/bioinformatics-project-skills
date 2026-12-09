# TOPMed imputation procedure

Documented procedure (flowchart, no runnable commands): pre-imputation checks, TOPMed server imputation, post-imputation filtering. Provenance: Qing Li.

```bash
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# URL: https://imputationserver.readthedocs.io/en/latest/prepare-your-data/
# https://imputation.biodatacatalyst.nhlbi.nih.gov/#!pages/login
#━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# PHASE 1 — Local pre-upload QC
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# vcf.gz (~2M SNPs)  +  bed/bim/fam
# │
# ▼
# perl HRC-1000G-check-bim.pl -b <bim> -f <freq> \
#     -r HRC.r1-1.GRCh37.wgs.mac5.sites.tab -h
# │   → generates Run-plink.sh
# │     (strand flips, allele mismatch removal)
# ▼
# sh Run-plink.sh
# │
# ▼
# vcfCooker --in-bfile <bim> --ref <reference.fasta> \
#     --out <output.vcf> --write-vcf | bgzip
# │   → per-chromosome vcf.gz
# ▼
# checkVCF.py -r human_g1k_v37.fasta -o out mystudy_chr1.vcf.gz
# │   → resolve ref allele mismatches before upload
# ▼
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# PHASE 2 — Server-side imputation
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# Upload per-chromosome vcf.gz
# → imputation.biodatacatalyst.nhlbi.nih.gov
# │
# ▼
# [server] TOPMed imputation
# │   array ~2M SNPs → imputed ~8M SNPs
# │   output: encrypted per-chromosome vcf.gz
# ▼
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# PHASE 3 — Post-download filtering
# ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
# Decrypt archive (server-provided password)
# │
# ▼
# Filter:  MAF >= 0.01
#          R²  >= 0.3
# │
# ▼
# Filtered imputed VCF → downstream analysis
```
