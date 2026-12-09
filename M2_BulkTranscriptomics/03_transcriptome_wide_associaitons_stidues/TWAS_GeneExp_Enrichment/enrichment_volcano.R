install.packages("BiocManager")
install.packages("readxl")
BiocManager::install("MASS")
BiocManager::install("ggplot2")
install.packages("patchwork")
install.packages("ggrepel")

library("ggplot2")
library("readxl")
library("patchwork")
library("ggrepel")

setwd("D:/PostDoc/Projects/Deconv_MethExpr/Manucript_Figures_Tables/")

# 示例数据
enrich_df <- read_excel("SupplementaryTables_20250618.xlsx", sheet = "S9")

# 添加一个列：-log10 FDR
enrich_df$logFDR <- -log10(enrich_df$`Adjusted.P.value (FDR)`)

# 绘制气泡图
p <- ggplot(enrich_df, aes(x = GeneRatio, y = reorder(Term, GeneRatio))) +
  geom_point(aes(size = Count, color = logFDR)) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(
    x = "Gene Ratio",
    y = "",
    size = "Gene Count",
    color = "-log10(FDR)"
  ) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 10))

#ggsave("Figures_raw/Enrichment_Volcano/enrich_bubble.png", plot = p, width = 6, height = 4)


### Volcano for the single cell differential
SC_DE <- read_excel("SupplementaryTables_20250618.xlsx", sheet = "S10", skip=3)

SC_DE_AD_MISH <- SC_DE[c("...1", "Match_TWAS_MWAS...17","log2FC...16","FDR...19")]
SC_DE_AD_MISH <- SC_DE_AD_MISH[SC_DE_AD_MISH["Match_TWAS_MWAS...17"]=="Y", ] #select same direct with TWAS
SC_DE_AD_MISH <- SC_DE_AD_MISH[!is.na(SC_DE_AD_MISH["FDR...19"]), ] # remove genes rows without FDR
SC_DE_AD_MISH$negLogP <- -log10(SC_DE_AD_MISH$FDR...19)
SC_DE_AD_MISH$log2FC <- SC_DE_AD_MISH$log2FC...16
SC_DE_AD_MISH$Sig <- with(SC_DE_AD_MISH, ifelse(FDR...19 < 0.05 & abs(log2FC...16) > 1, "Yes", "No"))
SC_DE_AD_MISH$SigGroup <- with(SC_DE_AD_MISH, ifelse(
  Sig == "Yes" & log2FC > 0, "Up",
  ifelse(Sig == "Yes" & log2FC < 0, "Down", "NS")
))
SC_DE_AD_MISH_unique <- SC_DE_AD_MISH[!duplicated(SC_DE_AD_MISH), ]
print(dim(SC_DE_AD_MISH_unique))

SC_DE_AD_MSS <- SC_DE[c("...1", "Match_TWAS_MWAS...21","log2FC...20","FDR...23")]
SC_DE_AD_MSS <- SC_DE_AD_MSS[SC_DE_AD_MSS["Match_TWAS_MWAS...21"]=="Y", ]
SC_DE_AD_MSS <- SC_DE_AD_MSS[!is.na(SC_DE_AD_MSS["FDR...23"]), ] # remove genes rows without FDR
SC_DE_AD_MSS$negLogP <- -log10(SC_DE_AD_MSS$FDR...23)
SC_DE_AD_MSS$log2FC <- SC_DE_AD_MSS$log2FC...20
SC_DE_AD_MSS$Sig <- with(SC_DE_AD_MSS, ifelse(FDR...23 < 0.05 & abs(log2FC...20) > 1, "Yes", "No"))
SC_DE_AD_MSS$SigGroup <- with(SC_DE_AD_MSS, ifelse(
  Sig == "Yes" & log2FC > 0, "Up",
  ifelse(Sig == "Yes" & log2FC < 0, "Down", "NS")
))
SC_DE_AD_MSS_unique<-SC_DE_AD_MSS[!duplicated(SC_DE_AD_MSS),]
print(dim(SC_DE_AD_MSS_unique))

SC_DE_SER_MISH <- SC_DE[c("...1", "Match_TWAS_MWAS...25","log2FC...24","FDR...27")]
SC_DE_SER_MISH <- SC_DE_SER_MISH[SC_DE_SER_MISH["Match_TWAS_MWAS...25"]=="Y", ] #select same direct with TWAS
SC_DE_SER_MISH <- SC_DE_SER_MISH[!is.na(SC_DE_SER_MISH["FDR...27"]), ] # remove genes rows without FDR
SC_DE_SER_MISH$negLogP <- -log10(SC_DE_SER_MISH$FDR...27)
SC_DE_SER_MISH$log2FC <- SC_DE_SER_MISH$log2FC...24
SC_DE_SER_MISH$Sig <- with(SC_DE_SER_MISH, ifelse(FDR...27 < 0.05 & abs(log2FC...24) > 1, "Yes", "No"))
SC_DE_SER_MISH$SigGroup <- with(SC_DE_SER_MISH, ifelse(
  Sig == "Yes" & log2FC > 0, "Up",
  ifelse(Sig == "Yes" & log2FC < 0, "Down", "NS")
))
SC_DE_SER_MISH_unique<-SC_DE_SER_MISH[!duplicated(SC_DE_SER_MISH),]
print(dim(SC_DE_SER_MISH_unique))

SC_DE_SER_MSS <- SC_DE[c("...1", "Match_TWAS_MWAS...29","log2FC...28","FDR...31")]
SC_DE_SER_MSS <- SC_DE_SER_MSS[SC_DE_SER_MSS["Match_TWAS_MWAS...29"]=="Y", ] #select same direct with TWAS
SC_DE_SER_MSS <- SC_DE_SER_MSS[!is.na(SC_DE_SER_MSS["FDR...31"]), ] # remove genes rows without FDR
SC_DE_SER_MSS$negLogP <- -log10(SC_DE_SER_MSS$FDR...31)
SC_DE_SER_MSS$log2FC <- SC_DE_SER_MSS$log2FC...28
SC_DE_SER_MSS$Sig <- with(SC_DE_SER_MSS, ifelse(FDR...31 < 0.05 & abs(log2FC...28) > 1, "Yes", "No"))
SC_DE_SER_MSS$SigGroup <- with(SC_DE_SER_MSS, ifelse(
  Sig == "Yes" & log2FC > 0, "Up",
  ifelse(Sig == "Yes" & log2FC < 0, "Down", "NS")
))
SC_DE_SER_MSS_unique<-SC_DE_SER_MSS[!duplicated(SC_DE_SER_MSS),]
print(dim(SC_DE_SER_MSS_unique))


# 绘图
volcano_plot <- function(df){
  p <- ggplot(df, aes(x = log2FC, y = negLogP)) +
    geom_point(aes(color = SigGroup), alpha = 0.7, size = 2) +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "gray")) +
    theme_bw() +
    labs(
      x = "log2(Fold Change)",
      y = "-log10(FDR)",
      color = "Significance"
    ) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
    # 添加基因名称标签（只标注显著基因）
    geom_text_repel(
      data = subset(df, Sig == "Yes"),
      aes(label = ...1),  # 假设你的基因列名为 gene
      size = 2,
      max.overlaps = 10
    )+ theme(legend.position = "none")
  return(p)
}

p1 <- volcano_plot(SC_DE_AD_MISH_unique)
p2 <- volcano_plot(SC_DE_AD_MSS_unique)
p3 <- volcano_plot(SC_DE_SER_MISH_unique)
p4 <- volcano_plot(SC_DE_SER_MSS_unique)

(p1 | p2) / (p3 | p4)



