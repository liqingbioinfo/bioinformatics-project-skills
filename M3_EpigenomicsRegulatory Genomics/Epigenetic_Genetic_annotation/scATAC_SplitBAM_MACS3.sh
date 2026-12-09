## Epigenomics Workshop 2025 [https://nbis-workshop-epigenomics.readthedocs.io/en/latest/index.html]

####===Generate BED files
###===========hmmratac
#AD+SER
# creat a list of CTs
cell_types=("ABS" "CT" "EE" "GOB" "STM" "TAC")
# Loop through each cell type
for CT in "${cell_types[@]}"; do
    echo "Processing $CT..."
    # Concatenate the two narrowPeak files
    cat ../Adenoma_${CT}_accessible_regions.narrowPeak ../Serrated_${CT}_accessible_regions.narrowPeak > ADSER_${CT}.cat.narrowPeak
    # Sort the concatenated file
    sort -k1,1 -k2,2n ADSER_${CT}.cat.narrowPeak > ADSER_${CT}.sorted.narrowPeak
    # Merge the sorted file
    bedtools merge -i ADSER_${CT}.sorted.narrowPeak > ADSER_${CT}.bed
done

bedtools merge -i ../Adenoma_ASC_accessible_regions.narrowPeak > ADSER_ASC.bed
bedtools merge -i ../Serrated_SSC_accessible_regions.narrowPeak > ADSER_SSC.bed

#Normal
cell_types=("ABS" "CT" "EE" "GOB" "STM" "TUF")
for CT in "${cell_types[@]}"; do
    echo "Processing $CT..."
    # Concatenate the two narrowPeak files
    bedtools merge -i ../Normal_${CT}_accessible_regions.narrowPeak > Normal_${CT}.bed
done

###===========callpeak
cell_types=("ABS" "CT" "EE" "GOB" "STM" "TAC")
# Loop through each cell type
for CT in "${cell_types[@]}"; do
    echo "Processing $CT..."
    # Concatenate the two narrowPeak files
    cat ../Adenoma_${CT}_peaks.narrowPeak ../Serrated_${CT}_peaks.narrowPeak > ADSER_${CT}.cat.narrowPeak
    # Sort the concatenated file
    sort -k1,1 -k2,2n ADSER_${CT}.cat.narrowPeak > ADSER_${CT}.sorted.narrowPeak
    # Merge the sorted file
    bedtools merge -i ADSER_${CT}.sorted.narrowPeak > ADSER_${CT}.bed
done

bedtools merge -i ../Adenoma_ASC_peaks.narrowPeak > ADSER_ASC.bed
bedtools merge -i ../Serrated_SSC_peaks.narrowPeak > ADSER_SSC.bed

#Normal
cell_types=("ABS" "CT" "EE" "GOB" "STM" "TUF")
for CT in "${cell_types[@]}"; do
    echo "Processing $CT..."
    # Concatenate the two narrowPeak files
    bedtools merge -i ../Normal_${CT}_peaks.narrowPeak > Normal_${CT}.bed
done


####===HMMATAC, HOMER, and Signac [Nature Methods], SnapATAC[NC]
####==========================MACS call peaks [ref: http://barc.wi.mit.edu/education/hot_topics/ATACseq_2024/ATACseq2024.pdf]
conda create -n py3_10 python=3.10
pip install macs3 #https://macs3-project.github.io/MACS/docs/INSTALL.html


macs3 hmmratac -i Adenoma_ABS.bam -f BAMPE -n Adenoma_ABS  #hmmratac for ATAC


# ATAC-seq paired-end data peakcalling on MACS3 - BAMPE vs (BAM and shift with extsize) 【https://www.biostars.org/p/9608965/#9608990】
# macs3 callpeak -h
# 5. Peak calling on scATAC-seq (paired-end mode):
    # $ macs3 callpeak -f BEDPE -t scATAC.fragments.tsv.gz -g hs -n test -B -q 0.01 -n test
# 6. Peak calling on scATAC-seq (paired-end mode):
    # $ macs3 callpeak -f FRAG -t scATAC.fragments.tsv.gz -g hs -n test -B -q 0.01 -n test
# 7. Peak calling on scATAC-seq (paired-end mode) and only for given barcodes:
    # $ macs3 callpeak -f FRAG -t scATAC.fragments.tsv.gz -g hs -n test -B -q 0.01 -n test --barcodes barcodes.txt
cd macs3_callpeak
macs3 callpeak -f BAMPE -t ../Adenoma_ASC.bam -g hs -n test -B -q 0.01 -n Adenoma_ASC


list_file="macs3.list"
for sample in $(cat "$list_file"); do
  echo "Submitting job for sample: $sample"
  sbatch --job-name=${sample} macs3.sh ${sample}
done

vi macs3.sh
sample=$1
macs3 hmmratac -i ../${sample}.bam -f BAMPE -n ${sample}


###====Exception: Not enough training regions!
# --lower-cutoff: minimum fold-change for a region to be considered enriched. Default： 10 
# --upper-cutoff: maximum fold-change to avoid overly strong signals (which may be outliers or repetitive regions). Default： 20
# Customize base on results from "_cutoff_analysis.tsv"

macs3 hmmratac -i ../Adenoma_ASC.bam -f BAMPE -n Adenoma_ASC -l 10 -u 25 #scores [0-24], 157265 peaks; scores[25-48], 69704 peaks

macs3 hmmratac -i ../Adenoma_TUF.bam -f BAMPE -n Adenoma_TUF -l 10 -u 47 #scores [0-46], 57487901 peaks; scores[47-96], 19892436 peaks

macs3 hmmratac -i ../Serrated_CT.bam -f BAMPE -n Serrated_CT -l 10 -u 21 #scores [10-20], 163156 peaks; scores[21-40], 83206 peaks

macs3 hmmratac -i ../Serrated_SSC.bam -f BAMPE -n Serrated_SSC -l 10 -u 80 #scores [0-79], 60490 peaks; scores[80-99], 30221 peaks

# macs3 hmmratac -i ../Normal_TAC.bam #wired, as all scores[0-99] have 40878 npeaks
# macs3 hmmratac -i ../Serrated_TUF.bam  #wired, as all scores[0-99] have 40130 npeaks



#macs3 callpeak -t treatment.bam -f BAM -g hs -n sample_name --outdir macs3_output --nomodel --shift -100 --extsize 200 -q 0.01
# -t: Treatment file (BAM format)
# -c: Control file (optional)
# -f BAM: Format (BAM/SAM/BED)
# -g hs: Genome size (hs for human, mm for mouse, ce, dm, or a number like 2.7e9)
# -n: Name prefix for output files
# --outdir: Output directory
# --nomodel --shift -100 --extsize 200: For ATAC-seq or when not using MACS's fragment length model
# -q: FDR cutoff for peak detection (default is 0.05)




####==========================Download bam files===========================
wget -O Adenoma_ABS.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_ABS.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_ABS.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_ABS.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_ASC.bam  "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_ASC.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_ASC.bam.bai  "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_ASC.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_CT.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_CT.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_CT.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_CT.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_EE.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_EE.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_EE.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_EE.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_GOB.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_GOB.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_GOB.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_GOB.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_STM.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_STM.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_STM.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_STM.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_TAC.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_TAC.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_TAC.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_TAC.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_TUF.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_TUF.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Adenoma_TUF.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Adenoma_TUF.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_ABS.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_ABS.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_ABS.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_ABS.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_CT.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_CT.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_CT.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_CT.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_EE.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_EE.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_EE.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_EE.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_GOB.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_GOB.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_GOB.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_GOB.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_STM.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_STM.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_STM.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_STM.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_TAC.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_TAC.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_TAC.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_TAC.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_TUF.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_TUF.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Normal_TUF.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Normal_TUF.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_ABS.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_ABS.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_ABS.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_ABS.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_CT.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_CT.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_CT.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_CT.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_EE.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_EE.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_EE.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_EE.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_GOB.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_GOB.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_GOB.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_GOB.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_SSC.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_SSC.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_SSC.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_SSC.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_STM.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_STM.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_STM.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_STM.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_TAC.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_TAC.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_TAC.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_TAC.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_TUF.bam "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_TUF.bam?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O Serrated_TUF.bam.bai "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/split_bam/Serrated_TUF.bam.bai?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"


####==========================Code to seperate bam files===========================
#1 prepare barcode.txt according to cell condition and cell type information.

cat atac_barcode_condition_celltype.csv| sed 's/"//g' | awk -F',' '$2=="Adenoma" {print $0}' | awk -F',' '$3=="ABS" {print $1}' | awk -F'_' '{print $2}' > Adenoma_ABS.txt

cat Adenoma_ABS.txt| head -3

AAACGAACAAACAGTA-1

AAACGAACACATTCTT-1

AAACGAACAGACTAAA-1

GCCTACTGTGGAGTGT-1



# install <subset-bam> to split bam file with barcode information
conda install -c bioconda subset-bam


# run subset-bam and make index
subset-bam --bam Adenoma/input_possorted_bam.bam --cell-barcodes Adenoma_ABS.txt --out-bam Adenoma_ABS.bam

samtools index Adenoma_ABS.bam Adenoma_ABS.bam.bai

# sanity check whether cell type specific barcodes were preserved in splited bam files
samtools view Adenoma_ABS.bam | head -3

A00479:481:HTLN3DSX7:1:2162:32497:20290 163 chr1 9998 0 50M = 10182 234 CCATAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCFF,FFFFFFF:FFFFFFFFFFFFFFFFF:FFFFFFFFFF::FFFFFFF:F NM:i:1 MD:Z:1G48 AS:i:48 XS:i:48 CR:Z:GCCTACAGTGGAGTGT CY:Z:,:FFFF,FFFF:FFF: CB:Z:GCCTACTGTGGAGTGT-1 BC:Z:AAACGGCG QT:Z:FF:FFFF, RG:Z:Adenoma:MissingLibrary:1:HTLN3DSX7:1

A00479:481:HTLN3DSX7:1:1662:19162:15170 99 chr1 9998 0 50M = 10094 146 CCATAACCCTAACCCTAACCCTAACCCTAAACCTAACCCTAACCCTAAAC:F,FFF:FFFFFFFF,FFFFFFFFFFFFFF,FF,FFFF:FFFF,FFFF:F NM:i:3 MD:Z:1G28C17C1 AS:i:41 XS:i:47 CR:Z:AGCTATGAGATTACGA CY:Z:FFFFF,,,FFFFFFFF CB:Z:AGCTATGAGATTACGA-1 BC:Z:GGCGTTTC QT:Z:FFFFFFF: RG:Z:Adenoma:MissingLibrary:1:HTLN3DSX7:1

A00479:481:HTLN3DSX7:1:2329:12834:32205 99 chr1 9998 0 50M = 10178 230 CCATAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCF,,,:F,FFFFFF::FFFFFFFFFFF:F:FF,FFF,,,FFFF:FFF:FFF NM:i:1 MD:Z:1G48 AS:i:48 XS:i:48 CR:Z:CACCAGTTCTGGCCAG CY:Z:::F,,,,,FFFFFFFF CB:Z:CACCTGTTCTGGCCAG-1 BC:Z:TTGTAAGA QT:Z:,F,FFF:F RG:Z:Adenoma:MissingLibrary:1:HTLN3DSX7:1

# barcodes highlighted with red color are matched with Adenoma_ABS


# samtools view -H Serrated_EE.bam [Genome Length match hg38]
# | 染色体  | GRCh37（hg19）长度 | GRCh38（hg38）长度 |
# | ---- | -------------- | -------------- |
# | chr1 | 249250621      | 248956422      |
# | chr2 | 243199373      | 242193529      |
# | chr3 | 198022430      | 198295559      |


####==========================Download other files===========================
#============
cd 01_Adenoma
wget -O filtered_peak_bc_matrix.h5 "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/01_Adenoma/filtered_peak_bc_matrix.h5?rlkey=seqs94knafg6gvlulgch5q1so&dl=0" 

wget -O fragment.tsv.gz  "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/01_Adenoma/fragments.tsv.gz?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O fragment.tsv.gz.tbi "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/01_Adenoma/fragments.tsv.gz.tbi?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O singlecell.csv "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/01_Adenoma/singlecell.csv?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

#============
cd 02_Normal
wget -O filtered_peak_bc_matrix.h5 "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/02_Normal/filtered_peak_bc_matrix.h5?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O fragment.tsv.gz "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/02_Normal/fragments.tsv.gz?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O fragments.tsv.gz.tbi "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/02_Normal/fragments.tsv.gz.tbi?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O peaks.bed "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/02_Normal/peaks.bed?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O singlecell.csv "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/02_Normal/singlecell.csv?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

#============
cd 04_Cancer
wget -O filtered_peak_bc_matrix.h5 "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/04_Cancer/filtered_peak_bc_matrix.h5?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O fragments.tsv.gz "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/04_Cancer/fragments.tsv.gz?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O fragments.tsv.gz.tbi "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/04_Cancer/fragments.tsv.gz.tbi?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O peaks.bed "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/04_Cancer/peaks.bed?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O singlecell.csv "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/04_Cancer/singlecell.csv?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

#============
cd 05_Serrated_polyp
wget -O filtered_peak_bc_matrix.h5 "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/05_Serrated_polyp/filtered_peak_bc_matrix.h5?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O fragments.tsv.gz "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/05_Serrated_polyp/fragments.tsv.gz?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O fragments.tsv.gz.tbi "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/05_Serrated_polyp/fragments.tsv.gz.tbi?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O peaks.bed "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/05_Serrated_polyp/peaks.bed?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"

wget -O singlecell.csv "https://www.dropbox.com/scl/fo/tcj4ieuchctbc4srrwwdn/h/filtered_peak_bc_matrix/05_Serrated_polyp/singlecell.csv?rlkey=seqs94knafg6gvlulgch5q1so&dl=0"