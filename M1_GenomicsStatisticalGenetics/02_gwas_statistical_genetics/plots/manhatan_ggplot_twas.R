library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)

# lead novel variants
mk.mhtplt <- function(trait, inputfilename, genesOfInterest = NULL) {
  # Read TWAS result
  twas.res <- fread(paste0("/nobackup/sbcs/keep/data/GuoLab/backup/liq17/R01/IBD_proteins/", inputfilename), fill = TRUE)
  twas.res$BP <- as.numeric(twas.res$mid)  # mid-point of the gene
  twas.res$P <- as.numeric(twas.res$pvalue)
  # Basic color scheme for chromosomes
  chrom_colors <- c("#16423C", "#6A9C89")
  col_scheme <- rep(chrom_colors, length.out = 22)
  outfilename <- paste0(trait, "_TWAS_Manhattan.tiff")
  if (is.na(outfilename)) {
    print('Error: No output file name has been assigned!')
  } else {
    # Prepare dataset
    don <- twas.res %>%
      group_by(chr) %>%
      summarise(chr_len = max(BP, na.rm = TRUE)) %>%
      mutate(tot = cumsum(chr_len) - chr_len) %>%
      select(-chr_len) %>%
      left_join(twas.res, ., by = "chr") %>%
      arrange(chr, BP) %>%
      mutate(
        BPcum = BP + tot,
        is_highlight = ifelse(!is.null(genesOfInterest) & gene %in% genesOfInterest, "yes", "no")
      )
    don <- don %>%
      mutate(
        logp = -log10(P),
        logp_capped = ifelse(logp >= 20, 20, logp),  # cap at 30
        is_capped = ifelse(logp >= 20, "yes", "no"),
        is_sig = ifelse(logp >= -log10(0.05/nrow(don)), "yes", "no"),
      )
    axisdf <- don %>%
      group_by(chr) %>%
      summarize(center = (max(BPcum) + min(BPcum)) / 2)
    # Plotting
    p <- ggplot(don, aes(x = BPcum, y = logp_capped)) +
      geom_point(aes(color = as.factor(chr)), alpha = 0.8, size = 1.2) +
      geom_point(data = subset(don, is_sig == "yes"), 
                 color = "orange", size = 1.2) +
      #geom_text_repel(data = subset(don, is_sig == "yes"),
      #                aes(x = BPcum, y = logp_capped, label = gene),
      #                size = 2,nudge_y = 0.5,direction = "x", segment.color = "gray40",max.overlaps = Inf ) +
      scale_color_manual(values = col_scheme) +
      scale_x_continuous(label = axisdf$chr, breaks = axisdf$center) +
      scale_y_continuous(limits = c(0, 21), breaks = seq(0, 20, 5), expand = c(0, 0)) +
      geom_hline(yintercept = -log10(0.05 / nrow(don)), linetype = "dashed", color = "red") +
      theme_bw() +
      theme( text = element_text(family = "Arial"),
             legend.position = "none",
             panel.border = element_blank(),
             panel.grid = element_blank() ) +
      xlab("Chromosome") +
      ylab(expression(-log[10](italic(P)))) 
      #+ggtitle(paste0("TWAS Manhattan Plot: ", trait))
    # Optional: highlight genes of interest
    if (!is.null(genesOfInterest)) {
      p <- p + geom_point(data = subset(don, is_highlight == "yes"),
                          color = "red", size = 2)
    }
    # Save the plot
    ggsave(filename = outfilename, plot = p, width = 10, height = 6, dpi = 300, device = "tiff")
  }
}

mk.mhtplt("IBD_CD_UC","uniquegene_smallestP.csv")
