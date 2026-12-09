########################################LDAK########################################
#!/bin/bash
../ldak5.2.linux --logistic CAD.logistic --bfile /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD --pheno /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD.pheno
../ldak5.2.linux --thin thin --bfile /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD --window-prune .98 --window-kb 100
../ldak5.2.linux --calc-tagging thin --bfile /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD --extract thin.in --ignore-weights YES --power -.25 --window-kb 1000 --save-matrix YES
../ldak5.2.linux --sum-hers CAD.logistic.thin --tagfile ../ldak.thin.hapmap.gbr.tagging --summary CAD.logistic.summaries --matrix thin.matrix --check-sums NO

../ldak5.2.linux --logistic BD --bfile /work/long_lab/qli/WTCCC/GRCh37/BD_Data/BD --pheno /work/long_lab/qli/WTCCC/GRCh37/BD_Data/BD.pheno
../ldak5.2.linux --cut-weights sections --bfile /work/long_lab/qli/WTCCC/GRCh37/BD_Data/BD
../ldak5.2.linux --calc-weights-all sections --bfile /work/long_lab/qli/WTCCC/GRCh37/BD_Data/BD
mv ./sections/weights.short bld65
for i in {1..64}; do ln -s /work/long_lab/qli/edLMM/revision_202308/LDAK/bld$i ./bld$i; done
../ldak5.2.linux --calc-tagging BD --bfile /work/long_lab/qli/WTCCC/GRCh37/BD_Data/BD --ignore-weights YES --power -.25 --annotation-number 65 --annotation-prefix bld --window-kb 1000 --save-matrix YES
../ldak5.2.linux --sum-hers BD.lmm.bldldak --tagfile BD.tagging --summary lmm.summaries --matrix BD.matrix
../ldak5.2.linux --sum-hers BD.logistic.bldldak --tagfile BD.tagging --summary BD.summaries --matrix BD.matrix

Speed D, Holmes J, Balding DJ. 2020. Evaluating and improving heritability models using summary statistics. Nat Genet. 52(4):458-462.
Barrett JC, Clayton DG, Concannon P, Akolkar B, Cooper JD, Erlich HA, Julier C, Morahan G, Nerup J, Nierras C, Plagnol V, Pociot F, Schuilenburg H, Smyth DJ, Stevens H, Todd JA, Walker NM, Rich SS, Type 1 Diabetes Genetics Consortium

########################################GCTA########################################
gcta64 --bfile mydata --make-grm-bin --out mydata_allSNPs

gcta64 --grm mydata_allSNPs --pheno mydata.phen --mpheno 1 --reml --out trait1_without_relatives --grm-cutoff 0.05
#Remove one of a pair of individuals with estimated relatedness larger than the specified cut-off value (e.g. 0.05). GCTA selectively removes individuals to maximize the remaining sample size rather than doing it at random.


######################################Download LDAK##################################
https://dougspeed.com/ldak/; Annotation files based on hg19

##LDAK conducts linear mixed model
../ldak5.2.linux --thin le --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --window-prune .05 --window-kb 1000
../ldak5.2.linux --calc-kins-direct le --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --ignore-weights YES --power -1 --extract le.in
../ldak5.2.linux --linear lmm --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --pheno /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D.pheno --grm le
../ldak5.2.linux --sum-hers lmm.bld.ldak --tagfile bld.ldak.tagging --summary lmm.summaries --matrix bld.ldak.matrix

##LDAK conducts logistic regression, generates SNP summary statistics: https://dougspeed.com/single-predictor-analysis/
../ldak5.2.linux --logistic CAD --bfile /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD --pheno /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD.pheno

##Create tagging; https://dougspeed.com/calculate-taggings/
../ldak5.2.linux --cut-weights sections --bfile /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD
../ldak5.2.linux --calc-weights-all sections --bfile /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD

mkdir CAD_tagging
mv sections/weights.short CAD_tagging/bld65
for i in {1..64}; do ln -s /work/long_lab/qli/edLMM/revision_202308/LDAK/bld$i ./CAD_tagging/bld$i; done
../ldak5.2.linux --calc-tagging bld.ldak --bfile /work/long_lab/qli/WTCCC/GRCh37/CAD_Data/CAD --ignore-weights YES --power -.25 --annotation-number 65 --annotation-prefix CAD_tagging/bld --window-kb 1000 --save-matrix YES

##LDAK estimate per SNP heritability
../ldak5.2.linux --sum-hers bld.ldak --tagfile bld.ldak.tagging --summary CAD.summaries --matrix bld.ldak.matrix


##++++++++++++++Example files+++++++++++++++++++++++++++
./ldak5.2.linux --linear quant --bfile human --pheno quant.pheno
##Create tagging; https://dougspeed.com/calculate-taggings/
./ldak5.2.linux --cut-weights sections --bfile human
./ldak5.2.linux --calc-weights-all sections --bfile human
mv sections/weights.short bld65
unzip bld.zip
./ldak5.2.linux --calc-tagging bld.ldak --bfile human --ignore-weights YES --power -.25 --annotation-number 65 --annotation-prefix bld --window-cm 1 --save-matrix YES

#LDAK estiamte heritability
./ldak5.2.linux --sum-hers bld.ldak --tagfile bld.ldak.tagging --summary quant.summaries --matrix bld.ldak.matrix

#Download the summary statistics for height [https://dougspeed.com/summary-statistics/]
# https://dougspeed.com/pre-computed-tagging-files/
../ldak5.2.linux --sum-hers height --summary height.txt --tagfile bld.ldak.hapmap.gbr.tagging --check-sums NO
##+++++++++++++++++++++++++++++++++++++++++++++++++++++++++


##++++++++++++++Suggested by Dinghao, SUMMARY STATISTICS++++++++++++++++++++++++
/work/long_lab/qli/biosoft/plink --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --extract /work/long_lab/qli/edLMM/revision_202308/GCTA/T1D_edlmm_hg19.txt --make-bed --out T1D_edlmm

#LDAK-Thin:
../ldak5.2.linux --thin thin --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --window-prune .98 --window-kb 100
../ldak5.2.linux --calc-tagging thin --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --extract thin.in --ignore-weights YES --power -.25 --window-kb 1000 --save-matrix YES
../ldak5.2.linux --sum-hers trait.thin --tagfile ../ldak.thin.hapmap.gbr.tagging --summary lmm.summaries --matrix thin.matrix

../ldak5.2.linux --thin thin --bfile T1D_edlmm --window-prune .98 --window-kb 100
../ldak5.2.linux --calc-tagging thin --bfile T1D_edlmm --extract thin.in --ignore-weights YES --power -.25 --window-kb 1000 --save-matrix YES
../ldak5.2.linux --sum-hers trait.thin --tagfile ../ldak.thin.hapmap.gbr.tagging --summary ../T1D/lmm.summaries --matrix thin.matrix


#BLD-LDAK:
../ldak5.2.linux --cut-weights sections --bfile T1D_edlmm
../ldak5.2.linux --calc-weights-all sections --bfile T1D_edlmm
mv ./sections/weights.short bld65
for i in {1..64}; do ln -s /work/long_lab/qli/edLMM/revision_202308/LDAK/bld$i ./bld$i; done
../ldak5.2.linux --calc-tagging T1D_edlmm --bfile T1D_edlmm --ignore-weights YES --power -.25 --annotation-number 65 --annotation-prefix bld --window-kb 1000 --save-matrix YES
../ldak5.2.linux --sum-hers T1D_edlmm.bldldak --tagfile T1D_edlmm.tagging --summary ../T1D/lmm.summaries --matrix T1D_edlmm.matrix

###Code used during revision
../ldak5.2.linux --thin thin --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --window-prune .98 --window-kb 100
../ldak5.2.linux --calc-tagging thin --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --extract thin.in --ignore-weights YES --power -.25 --window-kb 1000 --save-matrix YES
../ldak5.2.linux --sum-hers T1D.lmm.thin --tagfile ../ldak.thin.hapmap.gbr.tagging --summary lmm.summaries --matrix thin.matrix --check-sums NO
../ldak5.2.linux --sum-hers T1D.logistic.thin --tagfile ../ldak.thin.hapmap.gbr.tagging --summary T1D.summaries --matrix thin.matrix --check-sums NO

../ldak5.2.linux --cut-weights sections --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D
../ldak5.2.linux --calc-weights-all sections --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D
mv ./sections/weights.short bld65
for i in {1..64}; do ln -s /work/long_lab/qli/edLMM/revision_202308/LDAK/bld$i ./bld$i; done
../ldak5.2.linux --calc-tagging T1D --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --ignore-weights YES --power -.25 --annotation-number 65 --annotation-prefix bld --window-kb 1000 --save-matrix YES
../ldak5.2.linux --sum-hers T1D.lmm.bldldak --tagfile T1D.tagging --summary lmm.summaries --matrix T1D.matrix
../ldak5.2.linux --sum-hers T1D.logistic.bldldak --tagfile T1D.tagging --summary T1D.summaries --matrix T1D.matrix

############ REML model to estiamte heritability from individual genotype [EMMAX and EDLMM have the same heritability given the same number of variants]
###Individual genotype [https://dougspeed.com/reml-and-blup/]
../ldak5.2.linux --thin le --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --window-prune .05 --window-kb 1000
../ldak5.2.linux --calc-kins-direct le --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --ignore-weights YES --power -1 --extract le.in
../ldak5.2.linux --reml T1D_le_reml --pheno /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D.pheno --grm le

/work/long_lab/qli/biosoft/plink --bfile /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D --extract /work/long_lab/qli/edLMM/revision_202308/GCTA/T1D_edlmm_hg19.txt --make-bed --out T1D_edlmm
../ldak5.2.linux --thin le --bfile T1D_edlmm --window-prune .05 --window-kb 1000
../ldak5.2.linux --calc-kins-direct le --bfile T1D_edlmm --ignore-weights YES --power -1 --extract le.in
../ldak5.2.linux --reml T1D_edlmm_le_reml --pheno /work/long_lab/qli/WTCCC/GRCh37/T1D_Data/T1D.pheno --grm le


#############################LDSC##################################
0. Download LD scores
[We recommend that for estimating heritability enrichment (i.e., %h2/%SNPs) of any annotation, including tissue-specific annotations, it is best to use baselineLD v2.2.]{https://github.com/bulik/ldsc/issues/476}

[Partitioned LD scores]{https://github.com/bulik/ldsc/wiki/LD-Score-Estimation-Tutorial}
--bimfile, the plink bim file of the dataset you will use to compute LD scores.
--annot-file, the name of the annot file to output. If this ends with .gz then the resulting file will be gzip-ed.



1. Get "rs" for GWAS
/work/long_lab/qli/biosoft/annovar/annotate_variation.pl T2D.hg19.v1.txt /work/long_lab/qli/biosoft/annovar/humandb/ -filter -build hg19 -dbtype avsnp150 &
/work/long_lab/qli/biosoft/annovar/annotate_variation.pl T2D.hg19.v2.txt /work/long_lab/qli/biosoft/annovar/humandb/ -filter -build hg19 -dbtype avsnp150 &

2. h2 for SNPs
./munge_sumstats.py --sumstats pgc.cross.full.2013-03.txt --N 17115 --out scz --merge-alleles w_hm3.snplist
./ldsc.py --h2 BD.emmax.sumstats.gz --ref-ld-chr eur_w_ld_chr/ --w-ld-chr eur_w_ld_chr/ --out BD.emmax.h2 --n-blocks 40 [only output h2 for a subset of variants, not individual variants]
