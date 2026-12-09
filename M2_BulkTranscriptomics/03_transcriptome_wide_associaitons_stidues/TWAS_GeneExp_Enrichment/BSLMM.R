# TWAS

### PredixCan

### BSLMM
```
/work/long_lab/qli/anaconda3/bin/gemma -bfile ENSG00000132703.3 -gk 1 -o ENSG00000132703.3  
/work/long_lab/qli/anaconda3/bin/gemma -bfile ENSG00000132703.3 -bslmm 1 -o ENSG00000132703.3
/work/long_lab/qli/anaconda3/bin/gemma -bfile ENSG00000132703.3 -epm output/ENSG00000132703.3.param.txt -emu output/ENSG00000132703.3.log.txt -ebv output/ENSG00000132703.3.bv.txt -k output/ENSG00000132703.3.cXX.txt -predict 1 -o ENSG00000132703.3
```
'''
-Kinship is estimated based on each gene genetic variants
-bslmm to estimate parameters
-predict is to predict the GREx based on genetic variants on a new dataset
'''
