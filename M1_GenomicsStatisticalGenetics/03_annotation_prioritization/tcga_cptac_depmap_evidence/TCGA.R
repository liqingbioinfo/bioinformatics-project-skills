# Run from the Genes_Func_Annotation folder with Rscript TCGA.R
.libPaths(c("../../data/raw/Rlib", .libPaths()))
suppressPackageStartupMessages(library(DESeq2))

# Each column contains raw counts for one donor and tissue.
counts_file <- "../../data/raw/TCGA_COAD_raw_counts.tsv.gz"
rna <- read.delim(counts_file, row.names = 1, check.names = FALSE,
                  colClasses = c("character", rep("integer", 499)))
donor <- make.names(substr(names(rna), 1, 12))
tissue <- ifelse(endsWith(names(rna), "-01"), "Tumor", "Normal")
samples <- data.frame(donor = factor(donor), tissue = factor(tissue), row.names = names(rna))
stopifnot(sum(tissue == "Tumor") == 458, sum(tissue == "Normal") == 41,
          length(unique(donor)) == 458, !anyDuplicated(names(rna)))

# Link the requested symbols to GDC IDs and the selected xWAS scores.
genes <- readLines("genes.txt")
map <- read.csv("../../data/raw/gene_map.csv")
xwas <- subset(read.csv("xWAS.csv", check.names = FALSE), as.logical(selected))
stopifnot(nrow(xwas) == 196, !anyDuplicated(xwas$Gene))
targets <- cbind(map[match(genes, map$Gene), ], xwas[match(genes, xwas$Gene), -1])
stopifnot(all(targets$gene_id %in% rownames(rna)))

compare <- function(keep, model, filename) {
  info <- droplevels(samples[keep, ])
  counts <- as.matrix(rna[, keep])
  counts <- counts[rowSums(counts) >= 10, ]
  message(nrow(counts), " genes in ", ncol(counts), " profiles")
  dds <- DESeqDataSetFromMatrix(counts, info, model)
  if ("donor" %in% all.vars(model)) {
    # The paired model needs more iterations for some low-count genes.
    dds <- estimateSizeFactors(dds)
    dds <- estimateDispersions(dds)
    fit <- nbinomWaldTest(dds, maxit = 1000)
    failed <- which(!mcols(fit)$betaConv)
    if (length(failed)) mcols(fit)$WaldPvalue_tissue_Tumor_vs_Normal[failed] <- NA_real_
    message(length(failed), " unconverged genes excluded")
  } else {
    fit <- DESeq(dds)
  }
  de <- results(fit, contrast = c("tissue", "Tumor", "Normal"), alpha = 0.05)

  # Only select candidate genes after genome-wide FDR adjustment.
  out <- targets
  rows <- match(out$gene_id, rownames(de))
  out$baseMean <- de$baseMean[rows]
  out$log2FoldChange <- de$log2FoldChange[rows]
  out$p <- de$pvalue[rows]
  out$FDR <- de$padj[rows]
  out$significant <- out$FDR < 0.05
  direction <- out$Z * out$log2FoldChange
  out$same_direction <- ifelse(direction == 0, NA, direction > 0)
  comparable <- !is.na(out$same_direction) & !is.na(out$FDR)
  out$support <- ifelse(comparable, out$significant & out$same_direction, NA)
  message(filename, " supported: ", sum(out$support, na.rm = TRUE))
  write.csv(out, filename, row.names = FALSE)
}

# Primary analysis uses all donors. The paired check controls for donor.
compare(rep(TRUE, ncol(rna)), ~ tissue, "TCGA_results.csv")
paired <- donor %in% donor[tissue == "Normal"]
compare(paired, ~ donor + tissue, "TCGA_paired_results.csv")
