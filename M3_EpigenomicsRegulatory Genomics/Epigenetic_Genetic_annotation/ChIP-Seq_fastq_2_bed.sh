#!/usr/bin
module purge
module load GCC/6.4.0-2.28
module load SAMtools/1.6
module load BWA/0.7.17

thread=8

batch=$1
sample=$2

############################### setting ###############################################
WORK_DIR=`pwd|perl -F"/" -lane '$p=join"/",@F[0..($#F)];print $p'`
echo "........................"
echo "run analysis in $WORK_DIR"
echo "........................"

if [[ $batch == "30-551987215" ]]; then
    input=/nobackup/sbcs/chenz27/CRC_TF/chipseq/30-551987215/00_fastq
fi 

if [[ $batch == "30-678220864" ]]; then
    input=/nobackup/sbcs/chenz27/CRC_TF/chipseq/30-678220864/00_fastq
fi

if [[ $batch == "30-705494159" ]]; then
    input=/nobackup/sbcs/chenz27/CRC_TF/chipseq/30-705494159/00_fastq
fi


gz1=`grep "$sample" $input/fq.gz.list |sed -n '1p'`
gz2=`grep "$sample" $input/fq.gz.list |sed -n '2p'`

FQ1=$input/$gz1
FQ2=$input/$gz2

ref=/nobackup/sbcs/scratch/chenzs/reference/Homo_sapiens_assembly19/Homo_sapiens_assembly19.fasta

#if [[ ! -d $batch/$sample ]]; then
 #   mkdir $WORK_DIR/$batch
  #  mkdir $WORK_DIR/$batch/$sample
#fi

output=$WORK_DIR/processed

################################ run #################################################
START=$(date +%s)

bwa mem -t $thread  -M -v 3 $ref  $FQ1 $FQ2  > $output/${sample}.sam

#samtools flagstat ${sample}.sam

samtools view -@ $thread -bt $ref.fai $output/${sample}.sam  -o $output/${sample}.bam
samtools sort -@ $thread -o $output/${sample}.sorted.bam $output/${sample}.bam
samtools index $output/${sample}.sorted.bam 

rm $output/${sample}.sam
rm $output/${sample}.bam


# mark duplicate                                                                                                                                                                                                                                     
module load picard/2.18.27

java -Xmx16g -jar $EBROOTPICARD/picard.jar MarkDuplicates VALIDATION_STRINGENCY=SILENT REMOVE_DUPLICATES=TRUE I=$output/${sample}.sorted.bam  O=$output/${sample}.sorted.md.bam M=$output/${sample}.sorted.md.bam_metrics.txt ASSUME_SORTED=true
samtools index $output/${sample}.sorted.md.bam
rm $output/${sample}.sorted.bam
rm $output/${sample}.sorted.bam.bai


samtools view -bhf 0x2 -o $output/${sample}.sorted.md.paired.bam $output/${sample}.sorted.md.bam  
samtools index $output/${sample}.sorted.md.paired.bam
rm $output/${sample}.sorted.md.bam
rm $output/${sample}.sorted.md.bam.bai


END=$(date +%s)
DIFF=$(( $END - $START ))
echo "It took $DIFF seconds for ${sample_id} Align"
