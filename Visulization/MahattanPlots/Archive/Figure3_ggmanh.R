###It's not the optimal way to draw edLMM and EMMAX results in one figure using the following code. 
###EMMAX results always missing in highlight or annotation ways. 

setwd("F:/PHD/Projects/edLMM/Manuscript_Figures_Tables_code/Figure3")
library(ggmanh)
#> Loading required package: ggplot2
library(SeqArray)
library(qqman)
library(dplyr)
#> Loading required package: gdsfmt
# https://r-graph-gallery.com/101_Manhattan_plot.html
# http://rstudio-pubs-static.s3.amazonaws.com/315576_85cccd774c29428ba46969316cbc76c0.html#font
# https://cran.r-project.org/web/packages/qqman/vignettes/qqman.html
# https://stackoverflow.com/questions/5854721/r-mirror-y-axis-from-a-plot

#######################################################################
##### WTCCC
set.seed(1000)
Dis="T2D"
input_emmax = paste0(Dis, "_emmax.csv")
input_edlmm = paste0(Dis, "_edlmm_adjust.csv")

## emmax
emmax = read.csv(input_emmax, header = TRUE) 
emmax_mh = emmax[,c(1:3)]
colnames(emmax_mh) = c("CHR","BP","P")
emmax_mh$SNP = paste(emmax_mh$CHR,emmax_mh$BP,sep = "_")
emmax_sig_mh = emmax_mh[emmax_mh$P<0.05/392937, ]


## edlmm Qing, standardized kinship, corrected gene expression, 392937
edlmm_Qing_adjust = read.csv(input_edlmm, header = TRUE) 
edlmm_mh = edlmm_Qing_adjust[,c(1:3)]
colnames(edlmm_mh) = c("CHR","BP","P")
edlmm_mh$SNP = paste(edlmm_mh$CHR,edlmm_mh$BP,sep = "_")
edlmm_sig_mh = edlmm_mh[edlmm_mh$P < 0.05/392937, ]


## Highlist edLMM unique
edlmm_unique = anti_join(x = edlmm_sig_mh, y = emmax_sig_mh, by = c("CHR","BP"))
edlmmOfInterest = edlmm_mh[which((edlmm_mh$CHR %in% edlmm_unique$CHR) & (edlmm_mh$BP %in% edlmm_unique$BP)),]

edlmm_mh$color[edlmm_mh$SNP %in% edlmmOfInterest$SNP] <- "edLMM unique"

odd_chrs=c(1,3,5,7,9,11,13,15,17,19,21)
even_chrs=c(2,4,6,8,10,12,14,16,18,20,22)
edlmm_mh$color[(edlmm_mh$CHR %in% odd_chrs) & (! edlmm_mh$SNP %in% edlmmOfInterest$SNP)  ] <- "odd"
edlmm_mh$color[(edlmm_mh$CHR %in% even_chrs) & (! edlmm_mh$SNP %in% edlmmOfInterest$SNP) ] <- "even"
highlight_colormap <- c("odd" = "#4197d8", "even" = "#a9a9a9", "edLMM unique" = "green")

#### Annotate EMMAX resutls 
emmax_unique = anti_join(x=emmax_sig_mh, y =  edlmm_sig_mh, by = c("CHR","BP"))
emmaxOfInterest = emmax_mh[which((emmax_mh$CHR %in% emmax_unique$CHR) & (emmax_mh$BP %in% emmax_unique$BP)),]
sig <- edlmm_mh$SNP %in% emmaxOfInterest$SNP
edlmm_mh$label <- ""
edlmm_mh$label[sig] <- sprintf("EMMAX unique: %i", 1:sum(sig))
edlmm_mh[edlmm_mh$label != "",]

edlmm_mh<-edlmm_mh[edlmm_mh$P<= 1e-02, ]

library(ggrepel)
options(ggrepel.max.overlaps = Inf)

tmp <- manhattan_data_preprocess(
  edlmm_mh, pval.colname = "P", chr.colname = "CHR", pos.colname = "BP",
  highlight.colname = "color", highlight.col = highlight_colormap,signif = c(0.05/392937, 1e-2)
)

g_highlight <- manhattan_plot(tmp, signif = c(0.05/392937, 1e-02), label.colname = "label", plot.title = Dis, y.label = "-log 10(P)", color.by.highlight = TRUE)
f = g_highlight+ scale_y_continuous(breaks = seq(2, 15, by = 2))

ggsave(filename = paste0(Dis,"_edlmm.pdf"), plot = f, width = 10, height = 6, dpi=400)



#### High light EMMAX with red failed !!!!
# emmax_unique = anti_join(x=emmax_sig_mh, y =  edlmm_Qing_adjust_sig_mh, by = c("chr","location"))
# emmaxOfInterest = emmax_mh[which((emmax_mh$CHR %in% emmax_unique$chr) & (emmax_mh$BP %in% emmax_unique$location)),]
# edlmm_mh$color[edlmm_mh$SNP %in% emmaxOfInterest$SNP] <- "EMMAX unqiue"
# 
# edlmm_mh$color[(edlmm_mh$CHR %in% odd_chrs)  & (! edlmm_mh$SNP %in% emmaxOfInterest$SNP) ] <- "odd"
# edlmm_mh$color[(edlmm_mh$CHR %in% even_chrs) & (! edlmm_mh$SNP %in% emmaxOfInterest$SNP) ] <- "even"
# 
# 
# highlight_colormap <- c("odd" = "#4197d8", "even" = "#a9a9a9","EMMAX unqiue"="red")
# 
# tmp <- manhattan_data_preprocess(
#   edlmm_mh, pval.colname = "P", chr.colname = "CHR", pos.colname = "BP",
#   signif = c(0.05/392937, 0.1), highlight.colname = "color", highlight.col = highlight_colormap
# )
# 
# g_highlight <- manhattan_plot(tmp, plot.title = Dis, y.label = "-log 10(P)", color.by.highlight = TRUE)
# g_highlight
# 
# ggsave(filename = paste0(Dis,"_EMMAX.pdf"), plot = g_highlight, width = 6, height = 4, dpi=300)

## 
#T2D: "#4197d8","#a9a9a9"
#T1D: "#ffd700", "#a9a9a9"
#HT: "#413595","#a9a9a9"
#RA: "#4a5226", "#a9a9a9"
#CAD: "#c29e8a", "#a9a9a9"
#CD: "#d581b6","#a9a9a9"
#BD: "#9dabcc","#a9a9a9"

