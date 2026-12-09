#bash run.sh Breast BRCA
#fun_file = snpld.txt_v3

tissue=$1
id=$2
fun_file=$3

if [[ ! -d $tissue ]]; then
    mkdir $tissue
fi

outdir=$tissue 

grep "^$id\b" $fun_file | perl -F"\t" -lane 'if($F[3]<1){}else{print "chr$F[3]\t$F[4]\t$F[4]\t$F[8]\t$F[0]\t$F[2]\t$F[1]"}'  > $outdir/${fun_file}_${id}.bed

CrossMap.py bed /nobackup/sbcs/scratch/chenzs/New_Public_data/liftover/hg38ToHg19.over.chain.gz  $outdir/${fun_file}_${id}.bed  $outdir/${fun_file}_${id}.bed.hg19

bed="$outdir/${fun_file}_${id}.bed.hg19"

## compuataional interaction

fantom5="/nobackup/sbcs/chenz27/CRC_pQTL/function_05082023/fantom5/enhancer_used_with_associated_gene.bed"
se_folder="/nobackup/sbcs/chenz27/CRC_pQTL/function_05082023/SuperEnhancer/PMID24119843"
fd_folder="/nobackup/sbcs/chenz27/CRC_pQTL/function_05082023/4dgenome"
ea_folder="/nobackup/sbcs/chenz27/CRC_pQTL/function_05082023/enatlas"

if [[ $id != "COADREAD" ]]; then

superenhancer=$se_folder/${tissue}_Super_enhancer.bed_with_gene_name.txt
fd=$fd_folder/${tissue}.4d.bed
enhancerAtlas=$ea_folder/${tissue}_enhancer_altas_used.bed

bedtools intersect -a $bed -b $fantom5 -wo | cut -f 1-11  > $bed.FANTOM5.intersection
bedtools intersect -a $bed -b $superenhancer -wo  | cut -f 1-11 > $bed.Superenhancer.intersection
bedtools intersect -a $bed -b $enhancerAtlas -wo  |cut -f 1-11 > $bed.enhancerAtlas.bed.intersection

fi

if [[ $id == "COADREAD" ]]; then

    superenhancer="/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/CRC_functional_genomic_data/SuperEnhancer/PMID24119843/Colon_Super_enhancer.bed_with_gene_name.txt_v2"
    fd="/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/CRC_functional_genomic_data/interaction/4Dgenome/4DGenome_HomoSapiens_hg19.txt_in_CRC_cell.txt_enhancer.txt"
    enhancerAtlas="/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/CRC_functional_genomic_data/EnhancerAtlas/enhancer_altas_used.bed"
    pmid1=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/CRC_functional_genomic_data/interaction/PMID34059508/GSE136889/GSE136629/update-09282023/PMID34059508.E_P_092023
    pmid2=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/CRC_functional_genomic_data/interaction/PMID32841603/update-09282023/GSE133928.E_P_092023
    pmid3=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/CRC_functional_genomic_data/interaction/PMID30224643/PMID30224643_E_P.bed_v2


    bedtools intersect -a $bed -b $fantom5 -wo | cut -f 1-11  > $bed.FANTOM5.intersection
    bedtools intersect -a $bed -b $superenhancer -wo  | cut -f 1-11 > $bed.Superenhancer.intersection
    bedtools intersect -a $bed -b $enhancerAtlas -wo  |cut -f 1-11 > $bed.enhancerAtlas.bed.intersection

    bedtools intersect -a $bed -b $pmid1 -wo |cut -f 1-10,12 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11]++' > $bed.pmid1.bed.intersection
    bedtools intersect -a $bed -b $pmid2 -wo |cut -f 1-10,12 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11]++' > $bed.pmid2.bed.intersection
    bedtools intersect -a $bed -b $pmid3 -wo |cut -f 1-11 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11]++' > $bed.pmid3.bed.intersection
    
    bedtools intersect -a $bed -b $fd -wo > $bed.4d.bed.intersection
    cut -f 1-9,13 $bed.4d.bed.intersection > $bed.4d.bed.intersection.v2

    cat $bed.enhancerAtlas.bed.intersection $bed.FANTOM5.intersection $bed.Superenhancer.intersection $bed.4d.bed.intersection.v2 $bed.pmid1.bed.intersection $bed.pmid2.bed.intersection  $bed.pmid3.bed.intersection > $bed.ALL.intersection
fi


if [[ $id == "BRCA" ]]; then

    pmid1=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/BRCA_functional_genomic_data/Breast_capture_Hi-C/PMID31910858/QIMRB_breast.promoterCaptureHiC_CHiCAGO_peakMatrix.txt_E_P
    bedtools intersect -a $bed -b $pmid1 -wo |cut -f 1-10,12 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12]++' > $bed.pmid.bed.intersection


    bedtools intersect -a $bed -b $fantom5 -wo | cut -f 1-11  > $bed.FANTOM5.intersection
    bedtools intersect -a $bed -b $superenhancer -wo  | cut -f 1-11 > $bed.Superenhancer.intersection
    bedtools intersect -a $bed -b $enhancerAtlas -wo  |cut -f 1-11 > $bed.enhancerAtlas.bed.intersection
    bedtools intersect -a $bed -b $fd -wo > $bed.4d.bed.intersection
    cut -f 1-11 $bed.4d.bed.intersection > $bed.4d.bed.intersection.v2

    cat $bed.enhancerAtlas.bed.intersection $bed.FANTOM5.intersection $bed.Superenhancer.intersection $bed.4d.bed.intersection.v2 $bed.pmid.bed.intersection > $bed.ALL.intersection
    
fi

if [[ $id == "PRAD" ]]; then
    pmid1=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/PRAD_functional_genomic_data/PMID34822763/HiChIP_LNCaP.filtered.E_P
    bedtools intersect -a $bed -b $pmid1 -wo |cut -f 1-10,12 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9]++' > $bed.pmid.bed.intersection

    # no 4d data for prostate cancer
    #bedtools intersect -a $bed -b $fd -wo > $bed.4d.bed.intersection 
    #cut -f 1-11 $bed.4d.bed.intersection > $bed.4d.bed.intersection.v2
    cat $bed.enhancerAtlas.bed.intersection $bed.FANTOM5.intersection $bed.Superenhancer.intersection $bed.4d.bed.intersection.v2 $bed.pmid.bed.intersection > $bed.ALL.intersection
fi

if [[ $id == "Lung" ]]; then
    pmid1=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/lung_functional_genomic_data/GSE151001/GSE151001_All.interactions.filtered_E_P
    bedtools intersect -a $bed -b $pmid1 -wo |cut -f 1-10,12 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9]++' > $bed.pmid.bed.intersection

    bedtools intersect -a $bed -b $fd -wo > $bed.4d.bed.intersection
    cut -f 1-11 $bed.4d.bed.intersection > $bed.4d.bed.intersection.v2

    cat $bed.enhancerAtlas.bed.intersection $bed.FANTOM5.intersection $bed.Superenhancer.intersection $bed.4d.bed.intersection.v2 $bed.pmid.bed.intersection | cut -f 1-11  > $bed.ALL.intersection
fi

if [[ $id == "OV" ]]; then
    pmid1=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/OV_functional_genomic_data/loop_info.csv_E_P
    bedtools intersect -a $bed -b $pmid1 -wo |cut -f 1-10,12 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9]++' > $bed.pmid.bed.intersection
 
    # no 4d data for ovary
    #bedtools intersect -a $bed -b $fd -wo > $bed.4d.bed.intersection
    #cut -f 1-11 $bed.4d.bed.intersection > $bed.4d.bed.intersection.v2
    
    cat $bed.enhancerAtlas.bed.intersection $bed.FANTOM5.intersection $bed.Superenhancer.intersection  $bed.pmid.bed.intersection | cut -f 1-11  > $bed.ALL.intersection
fi


if [[ $id == "PAAD" ]]; then
    pmid1=/nobackup/sbcs/chenz27/New_Public_data/functional_genomic_data/PAAD_functional_genomic_data/PMID34348759/tables5_loop.txt.filtered.E_P
    bedtools intersect -a $bed -b $pmid1 -wo |cut -f 1-10,12 | awk '!seen[$1,$2,$3,$4,$5,$6,$7,$8,$9]++' > $bed.pmid.bed.intersection
 
   bedtools intersect -a $bed -b $fd -wo > $bed.4d.bed.intersection
   cut -f 1-11 $bed.4d.bed.intersection > $bed.4d.bed.intersection.v2

   cat $bed.enhancerAtlas.bed.intersection $bed.FANTOM5.intersection $bed.Superenhancer.intersection $bed.4d.bed.intersection.v2 $bed.pmid.bed.intersection |cut -f 1-11 > $bed.ALL.intersection
fi


comp2line.hash.pl -c 4 -q $outdir/${fun_file}_${id}.bed.hg19  -d 4 -db $bed.ALL.intersection  -e |grep -v nocommon  > $outdir/${fun_file}_${id}.bed.hg19_interaction

sed -i 's/,ENSG[0-9]*//g' $outdir/${fun_file}_${id}.bed.hg19_interaction

awk '{if($7 == $18) print $0}' $outdir/${fun_file}_${id}.bed.hg19_interaction  > $outdir/${tissue}_protein_is_interactedGene.txt
