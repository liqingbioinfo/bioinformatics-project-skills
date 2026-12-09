#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Proximity-based variant -> gene links: every gene whose body overlaps a +/- window around each
# variant, with the distance to the gene body and to the TSS.
#
# Usage:
#   Rscript proximity_genes.R --config config/proximity_genes.example.yaml
#
# Interpretation: these links are positional candidates only. The nearest gene is often not the
# causal gene, and a window does not show regulation. Combine with QTL colocalization, SMR or
# functional data (../qtl_integration/) before calling a gene "prioritized".
#
# Provenance: written by Qing (Leah) Li in 2026-12, based on her get_cisgene_annotation() and
# get_gene_annotation() functions (formerly in qtl_integration/coloc_xqtl/coloc_gwas_xqtl_support.R, removed 2026-12, and
# ../../02_gwas_statistical_genetics/notes/Genotype_GWAS_Phenotype_process.md). One deliberate
# difference: those functions kept a gene only if its start or end fell inside the window, which
# misses a gene that spans the whole window (variant deep inside a long gene). Here any overlap counts.
# Validation status: tested on a small synthetic GTF (tests/); not yet run on a real locus list.
# -----------------------------------------------------------------------------
suppressMessages({
  library(yaml)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2 || args[1] != "--config") stop("Usage: Rscript proximity_genes.R --config <config.yaml>")
cfg <- yaml::read_yaml(args[2])

# ---- inputs -----------------------------------------------------------------
v <- fread(cfg$INPUT$variants_file)
vc <- cfg$INPUT$columns
setnames(v, old = c(vc$id, vc$chrom, vc$pos), new = c("variant_id", "chrom", "pos"))
v[, chrom := sub("^chr", "", as.character(chrom))]
v[, pos := as.integer(pos)]
if (anyNA(v$pos)) stop("Non-numeric positions in ", cfg$INPUT$variants_file)

gtf <- fread(cmd = paste("zcat -f", shQuote(cfg$REFERENCE$gtf), "| grep -v '^#'"),  # drop GTF header lines
             sep = "\t", header = FALSE, quote = "")
gtf <- gtf[V3 == "gene"]
attr_value <- function(x, key) sub(paste0('.*', key, ' "([^"]+)".*'), "\\1",
                                   ifelse(grepl(paste0(key, ' "'), x), x, NA_character_))
genes <- data.table(chrom = sub("^chr", "", gtf$V1), start = as.integer(gtf$V4), end = as.integer(gtf$V5),
                    strand = gtf$V7, gene_id = attr_value(gtf$V9, "gene_id"),
                    gene_name = attr_value(gtf$V9, "gene_name"), gene_type = attr_value(gtf$V9, "gene_type"))
keep_types <- unlist(cfg$FILTERS$gene_types)
if (length(keep_types) > 0) genes <- genes[gene_type %in% keep_types]
genes[, tss := ifelse(strand == "+", start, end)]

# ---- window overlap (any overlap of gene body with [pos - flank, pos + flank]) -------------------
flank <- as.numeric(cfg$WINDOW$flank_bp)
v[, `:=`(win_start = as.integer(pmax(pos - flank, 0)), win_end = as.integer(pos + flank))]
setkey(genes, chrom, start, end)
hits <- foverlaps(v, genes, by.x = c("chrom", "win_start", "win_end"),
                  by.y = c("chrom", "start", "end"), type = "any", nomatch = NULL)

# ---- distances and ranks ---------------------------------------------------
hits[, distance_to_gene_body := fifelse(pos < start, start - pos, fifelse(pos > end, pos - end, 0L))]
hits[, distance_to_tss := abs(pos - tss)]
hits[, variant_in_gene_body := distance_to_gene_body == 0]
setorder(hits, variant_id, distance_to_gene_body, distance_to_tss)
hits[, rank_by_gene_body_distance := seq_len(.N), by = variant_id]
hits[, evidence_type := "proximity"]

out_cols <- c("variant_id", "chrom", "pos", "gene_id", "gene_name", "gene_type", "strand", "start", "end",
              "tss", "distance_to_gene_body", "distance_to_tss", "variant_in_gene_body",
              "rank_by_gene_body_distance", "evidence_type")
dir.create(dirname(cfg$OUTPUT$file), recursive = TRUE, showWarnings = FALSE)
fwrite(hits[, ..out_cols], cfg$OUTPUT$file, sep = "\t")

no_gene <- setdiff(v$variant_id, hits$variant_id)
message(nrow(v), " variants; ", uniqueN(hits$variant_id), " with >=1 gene within ", format(flank, big.mark = ",", scientific = FALSE), " bp; ",
        length(no_gene), " with none", if (length(no_gene)) paste0(" (", paste(head(no_gene, 5), collapse = ", "), ")") else "")
