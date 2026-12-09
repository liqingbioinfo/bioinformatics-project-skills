#conda activate imlabtools 
model_prefix="GTEx_Pancreas"

# get model file
perl -F"\t" -lane 'print "$F[0]\t$F[1]\t$F[10]\t$F[6]\t$F[11]\t$F[11]"' ${model_prefix}_chr*_model_summaries.txt |sed 's/\t/,/g' |grep -v "NA" >  ${model_prefix}_models.csv
awk -F"," '!seen[$1,$2]++' ${model_prefix}_models.csv  > temp  #no duplicates
mv temp ${model_prefix}_models.csv
sed -i '1d' ${model_prefix}_models.csv #remove 1st line
sed -i '1i gene,genename,pred.perf.R2,n.snps.in.model,pred.perf.pval,pred.perf.qval'  ${model_prefix}_models.csv

# get weigth file
cat ${model_prefix}_chr*_weights.txt >  ${model_prefix}_weights.txt
awk '!seen[$1,$2]++' ${model_prefix}_weights.txt > temp
mv temp ${model_prefix}_weights.txt
sed -i '1d' ${model_prefix}_weights.txt
cat ${model_prefix}_weights.txt| perl -F"\t" -lane '{print "$F[1],$F[0],$F[5],$F[3],$F[4]"}' > ${model_prefix}_weights.csv
sed -i '1i rsid,gene,weight,ref_allele,eff_allele' ${model_prefix}_weights.csv

# get covariance file
cat ${model_prefix}_chr*_covariances.txt > ${model_prefix}_cov.txt
sed 's/ /\t/g' ${model_prefix}_cov.txt > ${model_prefix}_cov.txt_2
awk '!seen[$1,$2,$3]++' ${model_prefix}_cov.txt_2 > ${model_prefix}_cov.txt_3
#sort -k 1 ${model_prefix}_cov.txt_3 > ${model_prefix}_cov.txt_4
mv ${model_prefix}_cov.txt_3 ${model_prefix}_cov.txt
gzip ${model_prefix}_cov.txt
rm ${model_prefix}_cov.txt_2

##Note: if one gene appears in two different place in model file, SPrediXcan.py will show erros.

model_prefix="GTEx_Ovary"
# conda activate twasguo
Rscript ./src/weight2db.R ${model_prefix} #model_prefix

# PrediXcan
#conda activate SprediXcan
/work/long_lab/qli/biosoft/MetaXcan/software/SPrediXcan.py --model_db_path ${model_prefix}.db --covariance ${model_prefix}_cov.txt.gz --gwas_folder /work/long_lab/qli/postdoc/SixCancer_GWAS_SS/pancreatic/ --gwas_file_pattern ".*gz" --snp_column SNP --effect_allele_column A1 --non_effect_allele_column A2 --beta_column BETA  --pvalue_column P --output_file  ${model_prefix}.TWAS --verbosity 1

python R001PseuPadj.py ${model_prefix}


# performance R2 > 0.01
#perl -F"," -lane 'if($F[6]>0.01 & $F[9] > 1){print $_}' ${model_prefix}.TWAS  > ${model_prefix}.TWAS.R001
#perl -F"," -lane 'if($F[0]=~/:(ENSG\d+.\d+)/){print "$_,$1"}' ${model_prefix}.TWAS.R001 > ${model_prefix}.TWAS.R001.v2
# nopseudogene
#/work/long_lab/qli/biosoft/comp2line.hash.pl -c 2 -query_d1 , -q ${model_prefix}.TWAS.R001  -d 1 -db /work/long_lab/qli/ref/gencode/gencode.v26.annotation.gtf_nopseudogene -e  |grep -v nocommon > ${model_prefix}.TWAS.R001.nopseudogene
#Rscript p.adjust.R ${model_prefix}.TWAS.R001.nopseudogene

