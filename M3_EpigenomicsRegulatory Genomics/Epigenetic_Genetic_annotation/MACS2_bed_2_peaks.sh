
#ml GCCcore/.8.2.0 MACS2/2.2.7.1-Python-3.7.2
batch=$1
sample=$2
cell=$3

echo "The sample is $sample"

inputdir=/nobackup/sbcs/chenz27/CRC_TF/chipseq/analysis/processed
inputid=`grep "$batch" sample.list |grep "$cell"|grep -E "Input|INPUT" | cut -f 3` 
input=$inputdir/$inputid.sorted.md.paired.bam

echo "The input bam file is $input"

inputbam=$inputdir/$sample.sorted.md.paired.bam

echo "The sample bam file is $inputbam"

outdir=$inputdir/$sample

if [[ ! -d $outdir ]]; then
    mkdir $outdir 
fi

touch $outdir/$sample.mac2.log
macs2 callpeak -t $inputbam -c $input -f BAM -g 2864785220 -n $sample --outdir $outdir  2>$outdir/$sample.mac2.log

