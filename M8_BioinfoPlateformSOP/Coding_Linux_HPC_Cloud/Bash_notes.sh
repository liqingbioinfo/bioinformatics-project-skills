Quan Long
https://ucalgary.zoom.us/j/3585904412
Qingrun Zhang
https://ucalgary.zoom.us/j/9726525555    [PLoS2023$]https://www.editorialmanager.com/pcompbiol/l.asp?i=1769981&l=PUSXMODR 
Qing Zoom room
https://ucalgary.zoom.us/j/3710306903 Lq238960$$  VPN: Lq20240606$$$

xingyi.guo@vanderbilt.edu
Xingyi Guo
https://vanderbilt.zoom.us/j/5252748373  [ssh liq17@sbcs2.accre.vanderbilt.edu, cd /data1]
/nobackup/sbcs/keep/data/GuoLab/backup

shutdown -s -t 1800

Qing Zoom room [qing.li.1@vanderbilt.edu]
https://vanderbilt.zoom.us/j/2621652889

Qingrun Zhang: group token is njd-100, but my ID is njd-100-02
#SBATCH --account=def-qingrunz-ab
#SBATCH --account=def-quanlong

https://www.frontiersin.org/my-frontiers/overview
width = 160 mm

【zhangtingting89@hotmail.com [Annie]
mjjun77@aliyun.com [mickle and maison]】

qing.li2@alumni.ucalgary.ca
qing.li2@ucalgary.ca [expire Oct 2024]
qing.li@vumc.org
qing.li.1@vanderbilt.edu

Doctor of Philosophy, Area of Study: Biochemistry and Molecular Biology, Specialization: Bioinformatics

Pathum:  My number is 587-643-4446 and my personal e-mail is pathumk@outlook.com. 
Prompts: Edit writing 
=================1=========================== 
I’m writing a paper on cancer, protein, drug for a leading medicine academic journal. 
Please rephrase it for clarity, coherence and conciseness, ensuring each paragraph flows into the next. 
Remove jargon. Use a professional tone.
Tweak the ending for a stronger transition to the next section.
=================2===========================
This rendition prioritizes clarity, formality, accuracy, and fluency, ensuring it resonates with a sophisticated academic audience. Less passive, more active tone. 

Prompts: Peer Review
=================1==========================
“Assume you’re an expert and seasoned scholar with 20+ years of academic experience in [field]. On the basis of my summary of a paper in [field], where the main focus is on [general topic], provide a detailed review of this paper, in the following order: 
1) briefly discuss its core content; 
2) identify its limitations; and 
3) explain the significance of each limitation in order of importance. 
Maintain a concise and professional tone throughout.

Prompts: Optimizing editorial feedback
=================1==========================
On the basis of these notes, draft a letter to the author. 
Highlight the manuscript’s key issues and clearly explain why the manuscript, despite its interesting topic, might not provide a substantial enough advancement to merit publication. 
Avoid jargon. Be direct. Maintain a professional and respectful tone throughout.


####Notepad++ tips#####
delete odd lines: ctrl+F, regular expression: ^[^\n]*\n([^\n]*) --> \1
delete even lines: add one line as "1111"

#################################################
####################LINUX########################
#################################################
ls -lR| grep "^-" | wc -l : check file number
lsb_release -a : to check the CentOS system for Linux

##awk Array to count the number of different value in one column
sq | grep "bwa" | awk '{print "scancel "$1}'
awk -F "\t" '{a[$2]++}END{for (x in a) {print x,a[x]}}' 71746_71747_71748_union.tsv.0_1.tsv
awk -F "," '{if($1==22)print $0}' BARD_BDO_GRU.index.csv > BARD_BDO_GRU.chr22.index.csv
awk 'NR==FNR{a[$2]++;next}!a[$2]' read1post read2post
awk -F "," '{if($1==1&&$2>=224160000&&$2<=224170000)print $0;else exit;}' super_csv_adj.csv > 1_690000_700000_1_224160000_224170000/r2.txt
awk -v OFS='\t' '{print $1, $6}' xx.tfam
awk '{a[$6]++}END{for(x in a){print x, a[x]}}'

===================screen==============
screen to run jobs continously and without slurm
1. create a screen: screen -S abc
2. exit temporary this screen : ctrl a d
3. check running screen: screen -ls
4. log into that running screen: screen -r abc
5. turn off the running screen: exit

===================kill multiple jobs take over GPU Memory======
fuser -v /dev/nvidia*
#!/bin/python
import os
pid = list(set(os.popen('fuser -v /dev/nvidia*').read().split()))
kill_cmd = 'kill -9 '+ ' '.join(pid)
print(kill_cmd)
os.popen(kill_cmd)

=============Generate sbatch files====================
sacct -e  [check available format terms]
seff [JID]
scontrol show job JOBID
sbatch -o a.out -e z.err a.sh 
scontrol show job 6693625

#!/bin/bash
#SBATCH --job-name=TWAS
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=10G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=7-0:0:0
#SBATCH --partition=cpu2021,cpu2022,cpu2023,cpu2019,theia,mtst
==============Compute Canada===========
#SBATCH --exclude=cdr2522
#SBATCH --partition=gpu-v100
#SBATCH --gres=gpu:2
==============ACCRE==============
[slurm_groups] can check what partition we can access
#SBATCH --account=accre_gpu_acc
#SBATCH --partition=turing
#SBATCH --array=1-1002%100 
#SBATCH --output=hsv_transform_%A_%a.out
arrayfile=`ls | awk -v line=$SLURM_ARRAY_TASK_ID '{if (NR == line) print $0}'` 
../hsv_transform $arrayfile

single/lattice 7 days; gpu 1 day; pawson; pawson-bf 5 hourse
java -jar -Xmx4g xx.jar -file 2&>1 > output.log &

# Command
module load bioconda/conda3
source activate peer
start=$SECONDS
Rscript GTExPEER.R ${SLURM_ARRAY_TASK_ID}
end=$SECONDS
echo "duration: $((end-start)) seconds."

#!/bin/python
cmd_file = open("","w")
cmd_file.write('#!/bin/bash\n')
cmd_file.write('#SBATCH --job-name=') 
cmd_file.write('#SBATCH --chdir=')  
cmd_file.write('#SBATCH --error=%x-%j.error\n')
cmd_file.write('#SBATCH --out=%x-%j.out\n')
cmd_file.write('#SBATCH --mem=10G\n')
cmd_file.write('#SBATCH --nodes=1\n')
cmd_file.write('#SBATCH --ntasks=1\n')
cmd_file.write('#SBATCH --cpus-per-task=1\n')
cmd_file.write('#SBATCH --time=7-0:0:0\n')
cmd_file.write('#SBATCH --partition=single,parallel,cpu2022,cpu2019,theia\n')

=============Jupyter notebook=====================
##ask for resources
salloc --partition=gpu-v100 --gres=gpu:1 --mem=40G -N1 -n1 --time=24:00:0 --cpus-per-task=10
##if you use tensorflow, which needs CUDA 10.1 [however the default CUDA in ARC is 10.2, you need to force system to use python in your own conda envirnment]
module load python/anaconda3-2019.10-tensorflowgpu

##open jupyter notebook
conda activate dl_env
/work/long_lab/qli/anaconda3/bin/jupyter notebook  [let the shell open]

##clean up outputs
jupyter nbconvert --ClearOutputPreprocessor.enabled=True --inplace Notebook.ipynb

##connect login with GPU nodes [another xshell window]
lsof -ti:8888| xargs kill -9

module load GCCcore/.11.3.0
module load CMake/3.24.3
module load SWIG/4.0.2

timeout 36000 ssh liq17@cn920 -NL 8889:localhost:8888  [ACCRE]  https://help.accre.vanderbilt.edu/index.php?title=R9_SSH_Access#
timeout 36000 ssh qing.li2@th22 -NL 8888:localhost:8888  [ARC]
timeout 36000 ssh qing.li2@mmg2 -NL 8888:localhost:8888 [let the shell open after entering the password]
ssh qli@dgx1.chgi.ucalgary.ca -NL 8888:localhost:8888
scp liq17@login.accre.vanderbilt.edu:/nobackup/sbcs/liq17/UKB/Eur_cis_1M_hg19_rs.tar.gz .   [on ARC as it requires VPN]

pip install ipython
pip install nbconvert
ipython nbconvert xx.ipynb --to script [will generate a .py script. No need to activate environment]
=====================read lines into bash list=================
IFS=$'\n' read -d '' -r -a lines < ./CGI.txt
echo "${#lines[@]}" ##check the length of array lines

cd ${SLURM_ARRAY_TASK_ID}
printf ${SLURM_ARRAY_TASK_ID}

cd /export/qlong/GROUP_DATA/Genomes/Human_GWAS/MSSNG/CGI/${lines[${SLURM_ARRAY_TASK_ID}]}
/export/home/qli/biosoft/plink --vcf real_variants.vcf --make-bed --out ${lines[${SLURM_ARRAY_TASK_ID}]}
cp ${lines[1]}.bed /gpfs/home/qli/MSSNG/${lines[${SLURM_ARRAY_TASK_ID}]}.bed
cp ${lines[1]}.bim /gpfs/home/qli/MSSNG/${lines[${SLURM_ARRAY_TASK_ID}]}.bim
cp ${lines[1]}.fam /gpfs/home/qli/MSSNG/${lines[${SLURM_ARRAY_TASK_ID}]}.fam

##plink
plink19 --bfile phg000015.filtered.BDO.plink --merge-list merge.list --indiv-sort 0 --make-bed --out ph15_16_merge
plink --bfile 10-0001-001 --merge-list merge.list --indiv-sort 0 --make-bed --out 7231

##gzip
-compress
gzip -f file (force files to be compressed)
gzip -r foldername (compress every folder)

-decompress
gzip -d file.gz

##file
文件的交集，并集
前提条件：每个文件中不得有重复行
1.取两个文件的并集（两个文件中一样的行只出现一次）cat file1 file2 | sort |uniq > file3
2.取两个文件的交集（只留下同时存在于两个文件中的行）cat file1 file2 | sort | uniq -d > file3
3.删除交集，留下其他的行 cat file1 file2 | sort | uniq -u > file3
4.计算重复行：sort <file> | uniq --count

两个文件合并
一个文件在上，一个文件在下
cat file1 file2 > file3
一个文件在左，一个文件在右
paste file1 file2 > file3

删除重复行：sort -n file | uniq > file_sorted

##vi
:n (will lead to the nth line)
: set number (will show line numbers)
/a (search for keyword "a")
u (undo)
ctrl+r (redo)

##sed
-i: edit-in-place
-e: remove
替换.tsv 文件中的非\t 符号
sed 's/\s/\t/g' file1 > file2
sed '/test/d;/boy/d' test.txt > test_new.txt
sed -n '1p' file1 // the 1st line of file1
sed -n '1,2p' file1 // the 1st and 2nd line of file1
sed -n '2,$p' file1 // from the 2nd to the last line of file1
sed -i 's/\<2\>/1/g' //precisely replace 2 by 1
sed -i '1d' file //remove the 1st line in file, cannot generate another file
sed -i 's/java/\/work\/long_lab\/qli\/java\/java\/jre1.8.0_121\/bin\/java/g' power2.sh
精准匹配： sed 's/\<1\>/0/g' #把单个存在的1变为0
 
##make a list of files in one folder
for a in "folder"/*
do
echo $a >>list_of_files_in_folder.txt
done

1. 如何取出两个文件的并集(重复的行只保留一份)？
2. 如何取出两个文件的交集(只留下同时存在于两个文件中的文件)？
3. 如何删除交集，留下其他的行？
1. cat file1 file2 | sort | uniq
2. cat file1 file2 | sort | uniq -d
3. cat file1 file2 | sort | uniq -u

字符串便数组： 
line=../CREL/1.l1
lines=(${line//// }) 1st / and last / is to seperate, 2nd / means not the initial meaning, 3rd / is the pattern to be splited
there must be a space at the end of 4th / in order to be get the array

awk向shell传入值 
shell 中的 var
awk 中的"'${var}'"
for i in {2..10}; do awk -F "\t" 'BEGIN{OFS="\t"}{print $1,$"'${i}'"}' sim_pheno.all.pheno > ./skat_pheno2/${i}.pheno; done

===========if file exist or not==================
cat 1.txt| while read line
do
echo ${line}
if [ -f "./ILMN/${line}/recalibrated_variants.vcf" ]; then 
    mkdir ${line}
    echo "${line} exits" >> log.txt
    cp ./ILMN/${line}/recalibrated_variants.vcf /work/long_lab/GROUP_DATA/Genomes/Human_GWAS/MSSNG/ILMN/${line}/
else
    echo "${line} does not exit" >> log.txt
fi
done

===========for loop=================
for i in {1..10..2};do
echo $i
done
{1,3,5,7,9}

=========merge vcf file============
ls *vcf > vcfs.list
java -jar GenomeAnalysisTK.jar -T CombineVariants -R $REF --variant vcfs.list -o combined.vcf -genotypeMergeOptions UNIQUIFY

bcftools view -Oz -o *.vcf.gz *.vcf
bcftools merge --merge all ms01e_phased.vcf.gz ms02g_phased.vcf.gz ms03g_phased.vcf.gz ms04h_phased.vcf.gz MA605_phased.vcf.gz MA611_phased.vcf.gz -O v > RBphased_variants.SixSamples.Final.vcf
bcftools merge 5909647c-05c4-47da-9bc9-30b77f21047a.vcf.gz 59da11f6-a74e-4dfc-bb32-c07084fdf8e1.vcf.gz -O v > ../2.vcf.gz

===============grep==============
grep -rn “abc” : check the string abc at which line

=========whether a string is contained in a line========
cat file| while read line
do
[[ ${line} ~= "protein_coding" ]] && echo ${line}
done

==============cpu/thread=========
查看物理cpu个数
grerep 'physical id' /proc/cpuinfo | sort -u

查看核心数量
grep 'core id' /proc/cpuinfo | sort -u | wc -l

查看线程数
grep 'processor' /proc/cpuinfo | sort -u | wc -l

=============find files===========
find /path -name "file.name"
find -type f -name '*.bed'  | wc -l

squeue -l | grep pawson
ls -l *.cmd | awk '{ print "sbatch " $9}'| sort -k 2 -g > sub.sh 

=============check chromosome=========
python
import re
x="[167.45660000]"
res = re.search(r'[0-9]+\.?[0-9]+',x)
r'[0-9]+\.?[0-9]*|\.[0-9]+'  : Leah
/^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)$/ : Tutorial
res = re.search(r'\d{1,2}',x)
y=re.search('ENSG\w*.\w{1,2}',s)
res.group()
chr_ = re.search(r'\d{1,2}',gene_exp.iloc[gene_index,0]).group()

if __name__ == "__main__":
    if len(sys.argv) <= 1:
        print >>sys.stderr, "please input two vcf files location "
    else:
        process(sys.argv[1], sys.argv[2])

=============list all dirs in a folder==========
ls --color=never -d */  #To list all directory
dir = $(ls --color=never -l ./ILMN | awk '/^d/' {print $NF})  [--color=auto/always/never, ^d starting with d, is a dir; ^[^d] not starting with d, is not a dir]
for i in dir:
do
echo $i > 1.txt
done

>> easiest way is : ls --color=never > 1.txt

=============command multiple lines:
:<<!

! [后面空一行]
=============Time================
now=$(date)
echo "$now"

=============ARC=================
under: /home/qing.li2 folder:  /work/long_lab/qli/anaconda3/bin/R [default]. Package install path: 
unless you load module R-3.6.2 Package install path: /home/qing.li2/R/x86_64-pc-linux-gnu-library
anaconda:  https://docs.conda.io/projects/conda/en/latest/_downloads/843d9e0198f2a193a3484886fa28163c/conda-cheatsheet.pdf

+++++++++++conda install r base++++++++++++++
conda create -n twasguo -c conda-forge r-base=4.3.1

+++++++++++conda export env to *.yml and install *.yml++++++++
conda activate x1
conda env export >  x1.yml 
conda env create -f x1.yml 
conda create --name zz
conda rename -n oldname newname
conda remove -n ENV_NAME --all
conda config --set channel_priority false

=============Compress============
##compress folders using tar and bzip2 [https://www.cyberciti.biz/faq/how-do-i-compress-a-whole-linux-or-unix-directory/]
tar -jcvf my-compressed.tar.bz2 /path/to/dir1/  --remove-files  【will delete the original files, not directory】
##compress folders using tar and gzip
tar -zcvf foldername.tar.gz foldername  #v will list all files, remove v will generate a final *.tar.gz file 
tar -zcf foldername.tar.gz foldername && rm -R foldername  
tar -cf - paths-to-archive | pigz -9 -p 32 > archive.tar.gz
tar -c --use-compress-program=pigz -f $1.tar.gz $1 && rm -R $1

-c for compress
-x for decompress

tar -jxvf my-compressed.tar.bz2
tar -zxvf aaa.txt.tar.gz && rm -rf aaa.txt.tar.gz [will remove aaa.txt.tar.gz]

##compress use parallel pbzip2 [https://linux.die.net/man/1/pbzip2]
pbzip2 -p4 -b15k myfile.tar

=============paste;cut============
paste */abundance.tsv | cut -f 1,2,5,10,15,20,25,30 > transcript_tpms_all_samples.tsv  # paste 6 csv file, then get column 1,2,5,10,15,20,25,30 and form a new tsv file
paste: join different files by columns  [need to make sure each file containing the same number of lines and the order of lines in each file is the same]
cut -f 1,2 -d ";" --output-delimiter="-" #split the file using ";", print 1st, 2nd column, join the output using "-"
cut -f 3 93_sig_protein.txt |grep -v protein|sort |uniq > 93_sig_protein.txt_indexSNP


for i in {09..24}
do
echo resS${i}.kallisto >> list.txt
done

cat list.txt | xargs paste
cat temp | xargs -n2 paste
-n2: refers to first two files paste at the first time, then the next two files and likewise as in the order specified in temp file.
if you want to paste all the files at once and in the order specified in temp file , then remove this option...

=============bash array===========
array=( one two three )
for i in "${array[@]}"
do
	echo $i
done

=============join=================
join <(sort -r file1) <(sort -r file2)
find . -type f -name "file*" -exec join '{}' +

=============md5sum===============
https://blog.csdn.net/imliuqun123/article/details/88838785
find test/ -type f -print0 | xargs -0 md5sum > check.md5 
md5sum -c check.md5 > complete.log
grep FAILED complete.log

=============sed================
sed '/^$/d' filename : remove empty line
sed -i 's/STRING_TO_REPLACE/STRING_TO_REPLACE_IT/g' filename: inplace'

============curl================
curl -K myconfig.txt -o output.txt 
curl -k -X GET 'URL' >> output.txt ##will not overwrite previous outputs in the output.txt file

=============FDR correction===========
from statsmodels.stats import multitest
reject, p_values_bf, _, _ = multitest.multipletests(df_nopseu_R001["pvalue"], method='bonferroni')
reject, p_values_fdr, _, _ = multitest.multipletests(df_nopseu_R001["pvalue"], method='fdr_bh')

=============p-value to t test statistic======
import numpy as np
from scipy.stats import t
# Set the degrees of freedom and alpha level (significance level)
df = 35369
alpha = 0.05
# Calculate the t-value from the p-value
p_value = 4.05723134129731e-05
t_value = t.ppf(1 - p_value/2, df)
print(t_value)

=============Numpy===========
#remove elements whose value is equal to 12
new_array = np.delete(original_array, np.where(original_array == 12))
pd_gwas_short["nlogAABCGwsu_P"] = list(np.negative(np.log10(np.array(pd_gwas_short["AABCGwsu_P.1"]))))
cp_cell_pairs = list({tuple(row) for row in siginfo[["cmap_name", "cell_iname"]].values})

==============GoogleCloud=======
Due to excessive data transfer costs, this directory is now available on a requester-pays basis at 
https://console.cloud.google.com/storage/browser/broad-alkesgroup-public-requster-pays. 
The downloader will pay transfer costs of $0.01-$0.15 per GB (depending on region) to google cloud.
/work/long_lab/qli/biosoft/google-cloud-sdk/bin/gsutil -m -u l2g-qing cp gs://basenji_barnyard/data/human/tfrecords/test-0-0.tfr .
$ gsutil cp gs://basenji_barnyard/hg38.ml.fa.gz ./ && gunzip hg38.ml.fa.gz

/nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/google-cloud-sdk/bin/gsutil -u l2g-qing cp gs://broad-alkesgroup-public-requester-pays/LDSCORE/eur_w_ld_chr.tar.bz2

/data/sbcs/GuoLab/backup/liq17/biosoft/google-cloud-sdk/bin/gsutil -u l2g-qing cp gs://gtex-resources/GTEx_Analysis_v8_QTLs/GTEx_Analysis_v8_EUR_sQTL_all_associations/Breast_Mammary_Tissue.v8.EUR.sqtl_allpairs.chr${i}.parquet .


/data/sbcs/GuoLab/backup/liq17/biosoft/google-cloud-sdk/bin/gsutil -u l2g-qing cp gs://broad-alkesgroup-public-requester-pays/Variant_effects/1000G_EUR_Phase3_plink/* . 

###### Excel operators/ Pandas #####Avoid generate supplementary table manually####
%pip install xlrd
%pip install openpyxl
%pip install xlsxwriter

==============write df to xlsx==============
writer =  pd.ExcelWriter('Supplementary_tables.xlsx',engine='xlsxwriter')
s1.to_excel(writer,  sheet_name='S1', na_rep="null",index=False)
writer.close()

==============read xlsx into df==============
import xlrd
xlsx_file = 'SupplementTables_20221219.xlsx'
df=pd.read_excel(xlsx_file,sheet_name="S2",header=1, engine="openpyxl") OR df = pd.read_excel(xlsx_file, sheet_name=dis_table.get(dis), engine="openpyxl")
--default engine = None
--“xlrd” supports old-style Excel files (.xls).
--“openpyxl” supports newer Excel file formats.
--“odf” supports OpenDocument file formats (.odf, .ods, .odt).
--“pyxlsb” supports Binary Excel files.

==============Operation of string to one column==============
df["A"].str.replace("ori","des") // .str.contains("nocommon")]
df["B"] = "chr"+df["A"]+"_b38"
df["Chrom"]=df["Chrom"].astype("str")

==============Join two columns to one==============
targets= thca_critical_sorted[['PathwayName', 'Genes']].agg('_'.join, axis=1)

==============Split one column to multiple=========
df[["chr","pos","ref","alt","build"]]=df["variant_id"].str.split("_",expand=True)
df.columns=["CHR","LONGID","Geno","POS_GRCh38","Minor","Major"] ###one [], not double [[]]
bim.columns=["CHR","SNPID","GenoInfo","POS","REF","ALT"]

pandas: df = pd.read_csv(filename, sep="(?<!<>)\s+", engine='python') 
df = pd.read_csv("your_file.csv", encoding='latin1') # a wide range of characters, legacy data or files with mixed character sets
df2_refine.groupby("finemapping_region")['Signal'].nunique()

==============Join two dataframe by column==============
pd.merge(df1, df2, left_index=True, right_index=True)
pd.merge(restaurant_ids_dataframe, restaurant_review_frame, on='business_id', how='outer', suffixes=('_df1', '_df2'))  #how="left"; "right"; "inner"; "outer"
df1.join(df2)
pd.concat([df1, df2], axis=1)

==============QC before output as a file==============
final_pqtls_df_refine=final_pqtls_df[~final_pqtls_df["ImpMAF"].str.contains("nocommon")]
final_pqtls_df_refine.duplicated(subset=['rsids'])
final_pqtls_df_refine.drop_duplicates(subset=['rsids'],inplace=True)
final_pqtls_df_refine.dropna(subset=['name', 'toy'], inplace=True)  
df['your column name'].isnull().sum()
df.isnull().sum().sum()
final_pqtls_df_refine.sort_values(["CHR","BP"]).to_csv("/work/long_lab/qli/Proteomics/colocalization/pqtls/"+ts+"/"+gene_name+".pqtls.csv",index=False)

==============scipy===============
pnorm: scipy.stats.norm.cdf()
qnorm: scipy.stats.norm.ppf()

==============Mateplotlib=============
plt.ylabel("Testing " + r'$R^2$')
R plots：  https://zhuanlan.zhihu.com/p/336912400
Circos: https://cloud.tencent.com/developer/article/1966462

==============AddOneColumn============
pd_gwas['ISSNP'] = np.where((pd_gwas["A1"].isin(SNPSET) & pd_gwas["A2"].isin(SNPSET)), "TRUE", "FALSE")
df['A']=df['A'].apply(np.exp)

df.mask(lambda x: x%2==0, lambda x: x+10)
df.where(x>0.5, lambda x: 1-x)

gwas_df_protein["freq"]=gwas_df_protein["freq"].astype("float")
gwas_df_protein["b"]=gwas_df_protein["b"].astype("float")
gwas_df_protein["b"] = list(np.where(gwas_df_protein["freq"]>0.5, -gwas_df_protein["b"], gwas_df_protein["b"]))
gwas_df_protein["freq"]=list(np.where(gwas_df_protein["freq"]>0.5, 1-gwas_df_protein["freq"], gwas_df_protein["freq"]))
final_df["A2"]=list(np.where(final_df["ref"]==final_df["A1"], final_df["alt"], final_df["ref"]))

================Linux Intall bioinformatic tools============
###turn tab files into tabix files
#bgzip, tabix tools:  http://www.htslib.org/download/. 
# 1. download *.tar.bz2 package
# 2. follow instructions: 
#     autoreconf -i  # Build the configure script and install files it uses
#     ./configure    # Optional but recommended, for choosing extra functionality
#     make
#     make install prefix=/path/to/installation/directory

du -h --max-depth=0 * 
seq 1 22 | parallel "/home/ec2-user/project/biosoft/plink2 --pfile  ../MEGA4_chr{} --glm no-firth hide-covar omit-ref --pheno MEGA4_pheno_set1.txt --pheno-col-nums 10 --covar MEGA4_pheno_set1.txt --covar-name Sex,Age,PC1,PC2,PC3,PC4,PC5 --covar-variance-standardize --min-af 0.01 --out set1_chr{}"

seq 1 512 | parallel '[ -f {} ] && tar -zcf /nobackup/l2_bioinfo1/tmp/data_for_Penformer/GenConsensusSeqs/{}.tar.gz {}'
ls -1 | parallel '[ -f {} ] && tar -zcf /nobackup/l2_bioinfo1/tmp/data_for_Penformer/GenConsensusSeqs/{}.tar.gz {}'

===============Python parallel==============================
import multiprocessing as mp
p_num=10
num=int(np.ceil(len(gtf_genes_select_list)/p_num)) #100 tasks, 10 threads, so 10 tasks per thread
p=mp.Pool(processes=p_num)
match_lists=p.map(function1,range(0,len(gtf_genes_select_list),num))
p.close()

###########Build a config file for python program#####
#A file named <config.ini>
[Section1]
dis=xx
date=xx

[Section2]
param1=xx
param2=xx

#In your python program
import configparser
config=configparser.ConfigParser()
config.read("config.ini")

dis=config.get('Section1','dis')
param1=config.get('Section1','param1')

######################AWS###########################################


CT="STM"
cat CRC_EUR_${CT}_1.hsq.csv > ../CRC_EUR_${CT}.csv
for i in {2..22}; do tail -n +2 CRC_EUR_${CT}_$i.hsq.csv >> ../CRC_EUR_${CT}.csv; done


#################Replace VCF head using AWK###########################

import sys
sys.path.append('/data/sbcs/GuoLab/backup/liq17/biosoft')
from UtilQing import *
gene_annot = get_gene_annotation("/nobackup/sbcs/liq17/ref/gencode/gencode.v47.annotation.gtf", 'gene')

import re
pattern="(ENSG\d+)"
xqtls_df_gene_id = [re.search(pattern, x).group(1) for x in list(set(xqtls_df[tag_col_name])) if re.search(pattern, x)]


awk -v new_line="$new_line" -v line_num="$line_number_to_replace" 'NR == line_num {$0 = new_line} {print}' TWAS.R03.chr${chr_num}.filter.recode.vcf > TWAS.R03.chr${chr_num}.filter.recodehead.vcf
/nobackup/sbcs/liq17/biosoft/plink --vcf TWAS.R03.chr${chr_num}.filter.recodehead.vcf --keep-allele-order --make-bed --out ./plink/TWAS.R03.chr${chr_num}.filter

###Liftover
from pyliftover import LiftOver
lo=LiftOver('hg19','hg38')  #'hg19', 'hg38'
hg19_pos_list=[]

for row_index in range(whole_blood_weights.shape[0]):
    chr_ = whole_blood_weights.iloc[row_index, 1]
    hg38_pos = whole_blood_weights.iloc[row_index, 0]
    new = lo.convert_coordinate("chr"+str(chr_), int(hg38_pos))
    if new is not None and (len(new)>0):
        hg19_pos = str(int(new[0][1]))
        hg19_pos_list.append(hg19_pos)
    else:
        print("Cannot convert from hg38 to hg19 "+str(chr_)+" "+str(hg38_pos))
        hg19_pos_list.append(str(np.nan))


### gtf
###Gencode
get_gene_annotation <- function(gene_annot_file_name, chrom)
{
    gene_df <- read.table(gene_annot_file,header=F,stringsAsFactors =F,sep="\t",fill=T)
    gene_df1 <- filter(gene_df,V3 %in% "gene")
    geneid <- str_extract(gene_df1[,9], "ENSG\\d+.\\d+")
    genename <- gsub("gene_name (\\S+);","\\1",str_extract(gene_df1[,9], "gene_name (\\S+);"), perl=T)
    gene_used <- as.data.frame(cbind(geneid,genename,gene_df1[,c(1,4,5,3,7)]))
    colnames(gene_used) <- c("geneid","genename","chr","start","end","anno","direction")
    gtf_used <- filter(gene_used,gene_used[,3] %in% (paste0('chr',chrom)))
    gtf_used
}

import site
print(site.getsitepackages())

import re
import pandas as pd
import re
import pandas as pd
def get_gene_annotation(gene_annot_file_name, feature):
    # Read the gene annotation file
    gene_df = pd.read_csv(gene_annot_file_name, comment="#", header=None, sep="\t", dtype=str, engine='python')
    # Filter for rows where the third column equals "gene"
    gene_df1 = gene_df[gene_df[2] == feature]
    # Extract the gene_id (ENSG) and gene_name using regular expressions
    geneid = gene_df1[8].apply(lambda x: re.search(r"ENSG\d+\.\d+", x).group() if re.search(r"ENSG\d+\.\d+", x) else None)
    transid = gene_df1[8].apply(lambda x: re.search(r"ENST\d+\.\d+", x).group() if re.search(r"ENST\d+\.\d+", x) else None)
    genename = gene_df1[8].apply(lambda x: re.search(r"gene_name (\S+);", x).group(1) if re.search(r"gene_name (\S+);", x) else None)
    genetype =  gene_df1[8].apply(lambda x: re.search(r"gene_type (\S+);", x).group(1) if re.search(r"gene_type (\S+);", x) else None)
    # Create the final dataframe with the required columns
    gene_used = pd.DataFrame({
        "geneid": geneid,
        "transid": transid,
        "genename": genename,
        "gene_type": genetype,
        "chr": gene_df1[0],
        "start": gene_df1[3],
        "end": gene_df1[4],
        "anno": gene_df1[2],
        "direction": gene_df1[6]})
    gene_used["transid"] = gene_used["transid"].str.replace("\"", "")
    gene_used["genename"] = gene_used["genename"].str.replace("\"", "")
    gene_used["gene_type"] = gene_used["gene_type"].str.replace("\"", "")
    return gene_used
gene_annot = get_gene_annotation("/nobackup/sbcs/liq17/ref/gencode/gencode.v26.annotation.gtf", 'gene')	
gene_annot = get_gene_annotation("/nobackup/sbcs/liq17/ref/gencode/gencode.v47.annotation.gtf", 'gene')
		
###Log files
import logging
logging.basicConfig(filename='process.log', level=logging.DEBUG, 
                    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s')
log = logging.getLogger('my_logger')

def _read_ref_ld(args, log):
    '''Read reference LD Scores.'''
    ref_ld = _read_chr_split_files(args.ref_ld_chr, args.ref_ld, log,
                                   'reference panel LD Score', ps.ldscore_fromlist)
    log.log(
        'Read reference panel LD Scores for {N} SNPs.'.format(N=len(ref_ld)))
    return ref_ld

###split_file_by_column
def split_file_by_column(input_file, output_dir):
	os.makedirs(output_dir,exist_ok=True)
	file_handles={}
	try:
		with open(input_file+".txt", "r") as file:
			header=file.readline()
			for line in file:
				columns=line.strip().split("\t")
				target_column_values=columns[6].replace("\s+","_")
				if target_column_values not in file_handles:
					output_file=os.path.join(output_dir, f'{input_file}.{target_column_values}.txt')
					file_handles[target_column_values]=open(output_file,"w")
					file_handles[target_column_values].write(header)
				file_handles[target_column_values].write(line)
	finally:
		for handle in file_handles.values():
			handle.close()
input_file = 'CD8_S100B_T_cell'
output_dir = 'CD8_S100B_T_cell'
split_file_by_column(input_file, output_dir)

####Annova
def for_annovar(variants_df, wk, out_prefix):
    variants_df=variants_df.drop_duplicates(subset=["ID"])
    varids_extend_df=variants_df["ID"].str.split("_",expand=True)
    varids_extend_df.columns=["CHR","POS","A2","A1","BUILD"]
    varids_extend_df["END"]=varids_extend_df["POS"]
    varids_extend_df[["CHR","POS","END","A2","A1"]].to_csv(wk+"/"+out_prefix+".forAnnova.txt",sep="\t",index=False,header=False)

## cleanformat pvar
wk="/nobackup/sbcs/chenz27/CRC_TF/twas/UVA/genotype/plink2/"
for chrom in range(1,23):
    b_s=pd.read_csv(wk+"chr"+str(chrom)+".dose.filter.R03.pvar", sep="\t")
    for_annovar(b_s, wk, str(chrom))
	
print("/nobackup/sbcs/liq17/biosoft/annovar/annotate_variation.pl "+str(chrom)+".forAnnova.txt /nobackup/sbcs/liq17/biosoft/annovar/humandb/ -filter -build hg38 -dbtype avsnp151")

## rsformat pvar
for chrom in range(1,23):
    wk="/nobackup/sbcs/chenz27/CRC_TF/twas/UVA/genotype/plink2/"
    pvar=pd.read_csv(wk+"chr"+str(chrom)+".dose.filter.R03.pvar", sep="\t")
    dropped_file=pd.read_csv(wk+str(chrom)+".forAnnova.txt.hg38_avsnp151_dropped", sep="\t", header=None)
    dropped_file.columns=["avsnp","SNP","chr","start","end","REF","ALT"]
    dropped_file=dropped_file.sort_values(by=["chr","start"])
    dropped_file["start"]=dropped_file["start"].astype("str")
    dropped_file["ID"]=dropped_file[["chr","start","REF","ALT"]].agg("_".join, axis=1)
    dropped_file["ID"]=dropped_file["ID"]+"_b38"
    pvar_dropped = pd.merge(pvar, dropped_file[["ID","SNP"]], on="ID", how="left")
    print(pvar_dropped[pvar_dropped["SNP"].isna()].shape)
    pvar_dropped_out=pvar_dropped[["#CHROM","POS","SNP","REF","ALT"]] ##CHROM	POS	ID	REF	ALT
    pvar_dropped_out.rename(columns={"SNP":"ID"},inplace=True)
    pvar_dropped_out.to_csv("/nobackup/sbcs/chenz27/CRC_TF/twas/UVA/genotype/plink2/rsformat/chr"+str(chrom)+".dose.filter.R03.pvar", na_rep=".", sep="\t", index=False)


第一： 刚认识的时候彼此的印象
第二： 我有做过什么违背你原则或者触碰底线的事情吗？
第三： 想过将来吗？
第四： 共同努力能实现未来吗？
第五： 哪些事情让你受不了。

=REPLACE(TEXT(G5,"0.00E+00"),SEARCH("E",TEXT(G5,"0.00E+00")),1,"x10")

###GeneSymbol ENSG
import mygene
mg = mygene.MyGeneInfo()
mg.metadata['available_fields']
genesymbol=[]
mg.querymany(genesymbol, scopes="symbol", fields=["ensembl.gene"], species="human", as_dataframe=True) #["uniprot", "ensembl.gene", "reporter"]

# !git clone https://github.com/broadinstitute/pyqtl.git
# !pip install ./pyqtl

###Check files in the folder
for folder in */; do
    folder=${folder%/}
    echo "$folder:"
    files=$(find "$folder" -maxdepth 1 -name "*.fq.gz")
    if [ -z "$files" ]; then
        echo "  No .fq.gz files found"
    else
        echo "$files" | sed 's/^/  /'   # indent each filename
        echo "  → Total: $(echo "$files" | wc -l) file(s)"
    fi
done

#####PEER
module load swig/4.2.1
module load gcc/10.3.0
module load StdEnv/2020
module load python/2.7.18
# Building PEER from scratch
cd /nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/build
cmake .. -DCMAKE_INSTALL_PREFIX=/nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/install
make install
export LD_LIBRARY_PATH=/nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/install/lib:$LD_LIBRARY_PATH
export PATH=/nobackup/sbcs/keep/data/GuoLab/backup/liq17/biosoft/peer/install/bin:$PATH 


ad_abs_model = ad_abs %>% filter(colnam %in% list)
out = ad_abs_model %>% group_by (Sample_Classification) %>% summarize (count = n_distinct(STUDYID.htan))

Proximity algorithm
Skip empty chromosomes?	 Y
Larger font?	
Annotation?	Y
Phenotype size	medium
Outline circles?	Y
Transparent lines?	
Omit chromosome lines?	Y
Thinner lines?	Y
Thicker chromosomes?


#### Dict to change names
##================R===========##
library("renv")
renv::init()
renv::install()
renv::snapshot()
renv::restore()

genotype_df <- as.data.frame(fread(paste0("/data/sbcs/GuoLab/backup/liq17/scTWAS/genotype/traw/COLONMAP_95.chr",chrom,".nodup.maf001.traw")))
geno_pheno_match_df <- as.data.frame(fread("/data/sbcs/GuoLab/backup/liq17/scTWAS/genotype/575samples_meta_20240904.csv"))
tmp_colnames = sub("^0_", "", colnames(genotype_df)) ##remove the 0_ in front of IDs
named_list <- setNames(geno_pheno_match_df$STUDYID_HTAN, geno_pheno_match_df$VCFHead)
##replace the genotype header by expression header
new_sample_names<-named_list[tmp_colnames[7:length(tmp_colnames)]]
new_colnames <- c(tmp_colnames[1:6], new_sample_names)
colnames(genotype_df) = new_colnames

##===============Python========##
sample_mappingID=pd.read_csv("/data/sbcs/GuoLab/backup/liq17/CRC_omic_data/twas/real_scRNA/genotype/575samples_meta_20240904.csv")
sample_mappingID_dict = dict(zip(sample_mappingID["VCFHead"],sample_mappingID["STUDYID_HTAN"]))
psam=pd.read_csv(f"/data/sbcs/GuoLab/backup/liq17/CRC_omic_data/twas/real_scRNA/genotype/COLONMAP_95.chr{chrom}.nodup.maf001.rs.psam", sep="\t")
psam["#IID"] = psam["#IID"].apply(lambda x: sample_mappingID_dict.get(x))