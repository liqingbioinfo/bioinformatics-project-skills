bed=$1

parallel -q  echo python /home/ec2-user/project1/ldsc/ldsc.py --l2 --bfile /home/ec2-user/project1/ldsc/ourtest/PartitionedLDScores/1000G_EUR_Phase3_plink/1000G.EUR.QC.{} --ld-wind-cm 1 --annot $bed.{}.annot.gz --out $bed.{} --print-snps  /home/ec2-user/project1/ldsc/ourtest/PartitionedLDScores/hapmap3_snps/hm.{}.snp ::: $(cat ../TF.chr.list) |parallel -j 22 bash -c
