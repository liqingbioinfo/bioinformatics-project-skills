if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("KEGG.db")
BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("enrichplot")
BiocManager::install("cowplot")
BiocManager::install("Cairo") 
BiocManager::install("msigdbr")

library(KEGG.db)
library(clusterProfiler)
library(org.Hs.eg.db)

setwd("E:/PHD/Projects/AE/AE-TWAS/Supporting_codes/WTCCC/")
wk1="E:/PHD/Projects/AE/AE-TWAS/Supporting_codes/WTCCC/T1Dall_res_FDR0.05.csv"
wk2="E:/PHD/Projects/AE/AE-TWAS/Supporting_codes/WTCCC/T1Dall_res_apo_FDR0.05.csv"
x<- read.table(wk1, sep=',',header = TRUE)
x_apo<- read.table(wk2, sep=',',header = TRUE) 

n_row=dim(x)[1]

x_diff<-x[x$p<0.05/n_row,]$gene_symbol
x_apo_diff<-x_apo[x_apo$p<0.05/n_row,]$gene_symbol
print(length(x_diff))
print(length(x_apo_diff))

#####======================KEGG

##=====X_diff
id<-bitr(x_diff, fromType= "SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db", drop = TRUE)
kk <- enrichKEGG(id$ENTREZID, organism="hsa",keyType = "kegg", pvalueCutoff=0.9,qvalueCutoff =0.9,use_internal_data=T)  
KKAN <- setReadable(kk, 'org.Hs.eg.db','ENTREZID') 
KKAN@result<-KKAN@result[KKAN@result$pvalue<0.005,]
write.csv(KKAN,"T1D_X_kegg.csv")
p<-dotplot(KKAN,showCategory = 100,color="pvalue",font.size = 12)
library(enrichplot)
library(cowplot)
library(Cairo) 
CairoFonts(
  regular="Times New Roman:style=Regular",
  bold="Helvetica:style=Bold",
  italic="Helvetica:style=Italic",
  bolditalic="Helvetica:style=Bold Italic,BoldItalic",
  symbol="Symbol"
)
CairoPDF(file ="T1D_X_kegg.pdf",width = 10, height =8 ) 
plot_grid(p)
dev.off()

##====X_apo_diff

id1<-bitr(x_apo_diff, fromType= "SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db", drop = TRUE)
kk <- enrichKEGG(id1$ENTREZID, organism="hsa",keyType = "kegg", pvalueCutoff=0.9,qvalueCutoff =0.9,use_internal_data=T)  
KKAN <- setReadable(kk, 'org.Hs.eg.db','ENTREZID') 
KKAN@result<-KKAN@result[KKAN@result$pvalue<0.005,]
write.csv(KKAN,"T1D_X_apo_kegg.csv")
p<-dotplot(KKAN,showCategory = 100,color="pvalue",font.size = 12)
library(enrichplot)
library(cowplot)
library(Cairo) 
CairoFonts(
  regular="Times New Roman:style=Regular",
  bold="Helvetica:style=Bold",
  italic="Helvetica:style=Italic",
  bolditalic="Helvetica:style=Bold Italic,BoldItalic",
  symbol="Symbol"
)
CairoPDF(file ="T1D_X_apo_kegg.pdf",width = 10, height =8 ) 
plot_grid(p)
dev.off()


####======================GO
library(msigdbr)
#get all GO for BP
m_BP <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP") %>% 
  dplyr::select(gs_name, entrez_gene)

#BP
set.seed(123) 

mmBP <- enricher(gene = id$ENTREZID,
                 pAdjustMethod= "BH",
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 TERM2GENE=m_BP)

mmBPAN <- setReadable(mmBP, 'org.Hs.eg.db','ENTREZID')

mmBPtable<-data.frame(GO="BP",mmBPAN)

mmBPtable$Description<-tolower(mmBPtable$Description)

#MF
m_MF <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "MF") %>% 
  dplyr::select(gs_name, entrez_gene)

set.seed(123) 
mmMF <- enricher(gene = id$ENTREZID,
                 pAdjustMethod= "BH",
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 TERM2GENE=m_MF)

mmMFAN <- setReadable(mmMF, 'org.Hs.eg.db','ENTREZID') 

mmMFtable<-data.frame(GO="MF",mmMFAN)

mmMFtable$Description<-tolower(mmMFtable$Description)

#CC
m_CC <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "CC") %>% 
  dplyr::select(gs_name, entrez_gene)
set.seed(123) 
mmCC <-enricher(gene = id$ENTREZID,
                pAdjustMethod= "BH",
                pvalueCutoff = 0.05,
                qvalueCutoff = 0.05,
                TERM2GENE=m_CC)

mmCCAN <- setReadable(mmCC, 'org.Hs.eg.db','ENTREZID') 

mmCCtable<-data.frame(GO="CC",mmCCAN)

mmCCtable$Description<-tolower(mmCCtable$Description)

GO_table<-rbind(mmBPtable,mmMFtable,mmCCtable) 
write.csv(GO_table,"T1D_X_GO.csv")

##plot
library(ggplot2)
CPCOLS <- c("#858585", "#EFC100", "#0072C3") #set up color
GO_table_df = data.frame(GO_table)
GO_table_df$number <- factor(rev(1:nrow(GO_table_df)))

#-logp
minus_log10 <- function(x){
  return(-1*log10(x))
}
GO_table_df$logp <- lapply((GO_table_df$pvalue),minus_log10)

#not more than 4 words and 40 char
shorten_names <- function(x, n_word=15){
    x <- paste(strsplit(x, "_")[[1]][2:min(length(strsplit(x,"_")[[1]]), n_word)],collapse=" ")
    return(x)
}

labels=(sapply((GO_table_df$Description),shorten_names))
names(labels) = rev(1:nrow(GO_table_df))

p <- ggplot(data=GO_table_df, aes(x=number, y=logp, fill=GO)) +
  geom_bar(stat="identity", width=0.8) + coord_flip() + 
  scale_fill_manual(values = CPCOLS) + theme_test() + 
  scale_x_discrete(labels=labels) +
  xlab("GO term") + 
  ylab("- log10(pvalue)") + 
  theme(axis.text=element_text(face = "bold",size=6)) +
  labs(title = "The Most Enriched GO Terms")

#coord_flip(...) ??????????????????:???x??????y?????????,??????????????????

pdf("T1D_go_enrichment.pdf")
p
dev.off()

