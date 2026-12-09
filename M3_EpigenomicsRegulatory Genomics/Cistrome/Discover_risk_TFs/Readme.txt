BC_SNP_TFbindings.txt: provided by Dr.Guo, contains each SNPs and correponding TF (0:not-bind,1:bind)
Co_occupancy_two_TFs.txt: contains beta of pair-TFs, the beta value is the column "beta_both" 
SingleTF_ChipseqData.txt: contains RNA-chipseq data and its beta values. But we only used 22 out of these 50 TFs, those 22 TFs are corresponding to those TFs in the "Twentytwo_TFs.txt"
According to above information, I generated a file "TFchip_TF_TFbeta.txt", which contains 22 chip-seq, 22 TFs, and there corresponding se and beta values
