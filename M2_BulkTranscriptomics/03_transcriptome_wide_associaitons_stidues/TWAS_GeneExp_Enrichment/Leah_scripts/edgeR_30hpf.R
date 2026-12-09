##transcripts to genes
library("tximport")
dir="E:/PHD/Projects/RNA_seq_CHIP_seq/Dr.Childs/scripts_20210316/res_unmassmed"
setwd(dir)
samples=c("resS09.kallisto","resS10.kallisto","resS11.kallisto","resS12.kallisto","resS13.kallisto","resS14.kallisto","resS15.kallisto","resS16.kallisto")
#samples2=c("resS17.kallisto","resS18.kallisto","resS19.kallisto","resS20.kallisto","resS21.kallisto","resS22.kallisto","resS23.kallisto","resS24.kallisto")
files <- file.path(dir,samples, "abundance.tsv")

names(files) <- paste0("sample", 9:16)
r2g <- read.table("Zebrafish_ENSEMBL_lawson_4.3.2.transcript_r2g.gtf", header=TRUE, sep="\t", quote = "")
txi <- tximport(files, type = "kallisto", tx2gene = r2g)
names(txi)

#DESeq2
library(DESeq2)
sampleTable <- data.frame(status = factor(rep(c("WD", "MUT"), each = 4)))
rownames(sampleTable) <- colnames(txi$counts)
dds <- DESeqDataSetFromTximport(txi, sampleTable, ~status)
# dds is now ready for DESeq() see DESeq2 vignette


idx <- rowSums(counts(dds, normalized=F) >= 5 ) >= 3
# idx <- rowSums(counts(dds)) > 10

dds <- dds[idx,]
rawdata<-counts(dds,normalized = F)
write.csv(rawdata,"count_filtered.csv")

rawdata <- read.delim("count_filtered.csv", check.names=T,stringsAsFactors=FALSE,sep = ",")
y <- DGEList(counts=rawdata[,2:9], genes=rawdata[,1])


##filtering and normalization##
y$samples$lib.size <- colSums(y$counts)

##TMM normalization is applied to this dataset to account for compositional difference between the libraries.##
y <- calcNormFactors(y)
y$samples
y$samples$group<- c("WD", "WD","WD","WD","MUT","MUT","MUT","MUT")
y$samples
design <- model.matrix(~0+group, data=y$samples)
y <- estimateDisp(y, design, robust=TRUE)

####two plots that miight need interpretation##
plotBCV(y)
plotMDS(y)

##the classic EdgeR approach##
et <- exactTest(y, pair=c("WD","MUT"))
summary(decideTests(et))
res_et<-topTags(et, n = Inf)
write.table(res_et, file="res_EdgeR_et.csv",quote = FALSE,sep = ",")
plotMD(et)
abline(h=c(-1.5, 1.5), col="blue")

##the glm approach##
fit <- glmQLFit(y, design)
norm_dis <- makeContrasts(groupMUT-groupWD, levels=design)
qlf <- glmQLFTest(fit, contrast=norm_dis)
summary(decideTests(qlf))
res_glm<-topTags(qlf, n = Inf)
write.table(res_glm, file="res_EdgeR_glm.csv",quote = FALSE,sep = ",")
plotMD(qlf)
abline(h=c(-1.5, 1.5), col="blue")

##the glmRT approach##
lrt <- glmLRT(fit,contrast = c(-1,1))
topTags(lrt)
summary(decideTests(lrt))
res_glmRT<-topTags(lrt, n = Inf)
write.table(res_glmRT, file="res_EdgeR_glmRT.csv",quote = FALSE,sep = ",")
plotMD(lrt)
abline(h=c(-1.5, 1.5), col="blue")


#=============A: Three edgeR methods================
EdgeR_et<-read.csv("res_EdgeR_et.csv",header = T,sep = ",")
colnames(EdgeR_et)
EdgeR_et["group"] <- "NotSignificant"
cutoff=1.5
EdgeR_et[which(EdgeR_et['FDR'] < 0.05 & abs(EdgeR_et['logFC']) > cutoff ),"group"] <- "Significant&FoldChange"

top_peaks = with(EdgeR_et, EdgeR_et$group=="Significant&FoldChange")
EdgeR_et["top_peaks"]<-top_peaks
EdgeR_et_top_genes = EdgeR_et$gene[which(EdgeR_et['top_peaks']=="TRUE")]


EdgeR_glm<-read.csv("res_EdgeR_glm.csv",header = T,sep = ",")
colnames(EdgeR_glm)
EdgeR_glm["group"] <- "NotSignificant"
cutoff=1.5
EdgeR_glm[which(EdgeR_glm['FDR'] < 0.05 & abs(EdgeR_glm['logFC']) > cutoff ),"group"] <- "Significant&FoldChange"

top_peaks = with(EdgeR_glm, EdgeR_glm$group=="Significant&FoldChange")
EdgeR_glm["top_peaks"]<-top_peaks
EdgeR_glm_top_genes = EdgeR_glm$gene[which(EdgeR_glm['top_peaks']=="TRUE")]


EdgeR_glmRT<-read.csv("res_EdgeR_glmRT.csv",header = T,sep = ",")
colnames(EdgeR_glmRT)
EdgeR_glmRT["group"] <- "NotSignificant"
cutoff=1.5
EdgeR_glmRT[which(EdgeR_glmRT['FDR'] < 0.05 & abs(EdgeR_glmRT['logFC']) > cutoff ),"group"] <- "Significant&FoldChange"

top_peaks = with(EdgeR_glmRT, EdgeR_glmRT$group=="Significant&FoldChange")
EdgeR_glmRT["top_peaks"]<-top_peaks
EdgeR_glmRT_top_genes = EdgeR_glmRT$gene[which(EdgeR_glmRT['top_peaks']=="TRUE")]
length(EdgeR_glmRT_top_genes)

library("ggVennDiagram")
library("ggplot2")
pdf("edgeR_classic_glm_glmRT.pdf")
edgeR_30_top_genes = list(Classic=EdgeR_et_top_genes,glm=EdgeR_glm_top_genes,glmRT=EdgeR_glmRT_top_genes)
myplot <- ggVennDiagram(edgeR_30_top_genes)+labs(title="30hpf_Kallisto_edgeR_sig<0.05_FD>1.5")
print(myplot)  
dev.off() 

#=============B: Kallisto+DESeq2 vs Kallisto+edgeR
diff_30 <- read.table(file = "E:/PHD/Projects/RNA_seq_CHIP_seq/Dr.Childs/scripts_20210316/res_unmassmed/DESeq2_results/30hpf/30_hpf_DESeq2_sig_res.csv",sep=",",header=TRUE)
colnames(diff_30)
diff_30["group"] <- "Significant"
cutoff=1.5
diff_30[which(diff_30['padj'] < 0.05 & abs(diff_30['log2FoldChange']) > cutoff ),"group"] <- "Significant&FoldChange"

top_peaks = with(diff_30, diff_30$group=="Significant&FoldChange")
diff_30["top_peaks"]<-top_peaks
diff_30_top_genes = diff_30$X[which(diff_30['top_peaks']=="TRUE")]

pdf("30hpf_KD_KE.pdf")
edgeR_30_top_genes = list(Kallisto_DESeq2=diff_30_top_genes,Kallisto_glm=EdgeR_glm_top_genes)
myplot <- ggVennDiagram(edgeR_30_top_genes)+labs(title="30hpf_Kallisto_DESeq2_vs_Kallisto_glm_sig<0.05_FD>1.5")
print(myplot)  
dev.off() 

#=============C: Kallisto+sleuth vs Kallisto+edgeR
diff_30 <- read.table(file = "E:/PHD/Projects/RNA_seq_CHIP_seq/Dr.Childs/scripts_20210316/res_unmassmed/Sleuth_log2_results/30hpf/kallisto_wald_test_lrt_gene_passed.csv",sep=",",header=TRUE)
colnames(diff_30)
diff_30["group"] <- "NotSignificant"
cutoff=1.5
diff_30[which(diff_30['qval'] < 0.05 & abs(diff_30['b']) > cutoff ),"group"] <- "Significant&FoldChange"

top_peaks = with(diff_30, diff_30$group=="Significant&FoldChange")
diff_30["top_peaks"]<-top_peaks
diff_30_top_genes = diff_30$target_id[which(diff_30['top_peaks']=="TRUE")]

pdf("30hpf_KS_KE.pdf")
edgeR_30_top_genes = list(Kallisto_sleuth=diff_30_top_genes,Kallisto_glm=EdgeR_glm_top_genes)
myplot <- ggVennDiagram(edgeR_30_top_genes)+labs(title="30hpf_Kallisto_sleuth_vs_Kallisto_glm_sig<0.05_FD>1.5")
print(myplot)  
dev.off() 