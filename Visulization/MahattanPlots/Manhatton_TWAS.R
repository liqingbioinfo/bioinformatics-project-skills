library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(readxl)

inputfilename="F:/Dropbox/GuoLab/COREAD_ToDrGuo/CRC_protein_2025/Manuscript_figures_tables/CRC_protein_supplementary_tables.xlsx"

# lead novel variants
gwas.ss<- read_excel(
  inputfilename,
  sheet = "EUR180K.predictable",
  skip = 1
)
# drop gene which start, end is NA, make geneBP column as (start+end)/2
gwas.ss<- gwas.ss[!is.na(gwas.ss$start) & !is.na(gwas.ss$end), ]
gwas.ss$geneBP <- (gwas.ss$start + gwas.ss$end) / 2


mk.mhtplt <- function(trait, gwas.ss) {
  # -------------------------
  # Prepare data
  # -------------------------
  gwas.ss <- gwas.ss %>%
    mutate(
      BP  = as.numeric(geneBP),
      P   = as.numeric(pvalue),
      CHR = as.numeric(gsub("^chr", "", chr)), 
      is_highlight = ifelse(BF < 0.05, "yes", "no")
    ) %>%
    filter(!is.na(BP), !is.na(P), !is.na(CHR))
  
  chrom_colors <- c("#16423C", "#6A9C89")
  
  outfilename <- paste0(trait, "_TWAS_Manhattan.tiff")
  
  # -------------------------
  # Cumulative position
  # -------------------------
  don <- gwas.ss %>%
    group_by(CHR) %>%
    summarise(chr_len = max(BP, na.rm = TRUE), .groups = "drop") %>%
    mutate(tot = cumsum(chr_len) - chr_len) %>%
    left_join(gwas.ss, by = "CHR") %>%
    arrange(CHR, BP) %>%
    mutate(BPcum = BP + tot)
  
  axisdf <- don %>%
    group_by(CHR) %>%
    summarise(center = mean(range(BPcum)), .groups = "drop")
  
  # -------------------------
  # TWAS significance threshold
  # -------------------------
  twas_thresh <- -log10(0.05 / 3350)  # Bonferroni
  
  # -------------------------
  # Plot
  # -------------------------
  ymax <- max(-log10(don$P), na.rm = TRUE)
  
  p <- ggplot(don, aes(BPcum, -log10(P))) +
    geom_point(
      aes(color = factor(CHR)),
      size = 1,
      alpha = 0.8
    ) +
    geom_point(
      data = subset(don, is_highlight == "yes"),
      color = "orange",
      size = 1.5
    ) +
    scale_color_manual(values = rep(chrom_colors, length.out = length(unique(don$CHR)))) +
    scale_x_continuous(
      breaks = axisdf$center,
      labels = axisdf$CHR
    ) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, ymax * 1.05)) +   # ⭐ 关键这一行
    geom_hline(
      yintercept = twas_thresh,
      linetype = "dashed",
      color = "red"
    ) +
    theme_bw() +
    theme(
      legend.position = "none",
      panel.border = element_blank(),
      panel.grid = element_blank(),
      text = element_text(family = "Arial")
    ) +
    labs(
      x = "Chromosome",
      y = expression(-log[10](P)),
      #title = paste0("TWAS Manhattan Plot for ", trait)
    )
  
  ggsave(
    outfilename,
    plot = p,
    width = 12,
    height = 8,
    units = "in",
    dpi = 500,
    device = "tiff"
  )
}

mk.mhtplt("CRC_Protein_EUR180K", gwas.ss)

