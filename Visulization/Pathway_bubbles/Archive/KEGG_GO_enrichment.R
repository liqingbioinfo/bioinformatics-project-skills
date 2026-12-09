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
library(ggplot2)


#setwd("E:/PHD/Projects/Hi-C/Revision_20201231/LLR/pvalues/")
#wk1="ILMM_sig_genes.csv"

setwd("E:/PHD/Projects/Hi-C/MS_preparation_4_journals/Epi_Revision_20210801/Submit_Oct21/MSSNG/")
wk1="CX_res.anno.genes.csv"
x<- unlist(read.table(wk1, sep=',',header = FALSE))
disease="MSSNG"
#####======================KEGG

##=====ASD
id<-bitr(x, fromType= "SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db", drop = TRUE)
kk <- enrichKEGG(id$ENTREZID, organism="hsa",keyType = "kegg", pvalueCutoff=1,qvalueCutoff =1,use_internal_data=T)  
KKAN <- setReadable(kk, 'org.Hs.eg.db','ENTREZID') 
KKAN@result<-KKAN@result[KKAN@result$pvalue<0.05,] #used to be 0.005
write.csv(KKAN,paste(disease,"_kegg.csv",sep = ""))
p<-dotplot(KKAN,showCategory = 100,color="pvalue",font.size = 12)
#library(enrichplot)
#library(cowplot)
#library(Cairo) 
#CairoFonts(
#  regular="Times New Roman:style=Regular",
#  bold="Helvetica:style=Bold",
#  italic="Helvetica:style=Italic",
#  bolditalic="Helvetica:style=Bold Italic,BoldItalic",
#  symbol="Symbol"
#)
#CairoPDF(file =paste(disease,"_X_kegg.png",sep = ""),width = 10, height =8) 
#plot_grid(p)
png(paste(disease,"_X_kegg.png",sep = ""),width=10, height=8)  ##save manually can address the shape of dots in AI
p
dev.off()

####======================GO
library(msigdbr)
#get all GO for BP
m_BP <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP") %>% 
  dplyr::select(gs_name, entrez_gene)

#ID
# id<-bitr(x_diff, fromType= "SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db", drop = TRUE)
id<-bitr(x, fromType= "SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db", drop = TRUE)


#BP
set.seed(123) 
mmBP <- enricher(gene = id$ENTREZID,
                 pAdjustMethod= "BH",
                 pvalueCutoff = 0.1,
                 qvalueCutoff = 0.1,
                 TERM2GENE=m_BP)

head(summary(mmBP))

mmBPAN <- setReadable(mmBP, 'org.Hs.eg.db','ENTREZID')

result1 = tryCatch(
  {mmBPtable<-data.frame(GO="BP",mmBPAN)}, 
  error = function(e) {a=FALSE}  #this will be returned to result
)
if(result1!="FALSE"){mmBPtable$Description<-tolower(mmBPtable$Description)}

#MF
m_MF <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "MF") %>% 
  dplyr::select(gs_name, entrez_gene)

set.seed(123) 
mmMF <- enricher(gene = id$ENTREZID,
                 pAdjustMethod= "BH",
                 pvalueCutoff = 0.1,
                 qvalueCutoff = 0.1,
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
                pvalueCutoff = 0.1,
                qvalueCutoff = 0.1,
                TERM2GENE=m_CC)

mmCCAN <- setReadable(mmCC, 'org.Hs.eg.db','ENTREZID') 

##ERRORarguments imply differing number of rows: 1, 0, no result from mmCCAN

mmCCtable<-data.frame(GO="CC",mmCCAN)

mmCCtable$Description<-tolower(mmCCtable$Description)

GO_table<-rbind(mmBPtable,mmMFtable,mmCCtable) 
GO_table<-rbind(mmBPtable,mmMFtable) # For RA X, as CCtables does not exist. 
#GO_table<-rbind(mmMFtable) # For RA X_apo, as CCtables does not exist. 
#write.csv(GO_table,paste(disease,"_GO.csv",sep = ""))

##plot
disease="MSSNG"
setwd("E:/PHD/Projects/Hi-C/MS_preparation_4_journals/Epi_Revision_20210801/Submit_Oct21/MSSNG/")
library(ggplot2)

CPCOLS <- c("#858585", "#EFC100") #set up color, "#0072C3"
GO_table_df = data.frame(read.csv("MSSNG_GO.csv"))
GO_table_df$number <- factor(rev(1:nrow(GO_table_df)))

#-logp
minus_log10 <- function(x){
  return(-1*log10(x))
}
GO_table_df$logp <- as.numeric(lapply((GO_table_df$pvalue),minus_log10))

#not more than 4 words and 40 char
shorten_names <- function(x, n_word=6){
  x <- paste(strsplit(x, "_")[[1]][2:min(length(strsplit(x,"_")[[1]]), n_word)],collapse=" ")
  return(x)
}

labels=(sapply((GO_table_df$Description),shorten_names))
names(labels) = rev(1:nrow(GO_table_df))

p<-ggplot(data=GO_table_df, aes(x=number, y=logp, fill=GO)) +
  geom_bar(stat="identity", width = 0.5, position = position_dodge(width=0.1)) + coord_flip() + 
  scale_fill_manual(values = CPCOLS) + theme_test() + 
  scale_x_discrete(labels=labels) +
  xlab("GO term") + 
  ylab("- log10(pvalue)") + 
  theme(axis.text=element_text(size=36),text = element_text(size = 36))



#+labs(title = "The Most Enriched GO Terms")

#coord_flip(...) 
pdf(paste(disease,"_GO_enrichment.pdf",sep = ""), width = 20, height =12)
#postscript(paste0(disease,"_GO_enrichment.eps"), width = 480, height = 480)
p
dev.off()

