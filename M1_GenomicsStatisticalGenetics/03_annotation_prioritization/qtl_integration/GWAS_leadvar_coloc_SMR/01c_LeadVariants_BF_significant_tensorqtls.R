#!/usr/bin/env Rscript
# tensorqtl_bed_file="/path/to/RNA-seq/UVA_CRC_RNA-seq/processed/Expr/463samples_423white_QN.expression.PEER_inverse_tensorqtl.bed.gz"
# lm_cis="/path/to/CRA_proteins_2026/xQTLs_Genes/Expr_QTLs/VUMC/Expr_EUR_ALL_cis_BFsig.csv"
# lm_trans="/path/to/CRA_proteins_2026/xQTLs_Genes/Expr_QTLs/VUMC/Expr_EUR_ALL_trans_BFsig.csv"
# gtf_file="/path/to/LQ_references/gencode/gencode.v26.annotation.gtf"
# lm_cis_trans_tensorqtl_pheno="/path/to/CRA_proteins_2026/xQTLs_Genes/Expr_QTLs/VUMC/lm_cis_trans_463samples_423white_QN.expression.PEER_inverse_tensorqtl.pheno.txt.gz"
# Rscript 01c_LeadVariants_BF_significant_tensorqtls.R   "$tensorqtl_bed_file"   "$lm_cis"   "$lm_trans"   "$gtf_file"   "$lm_cis_trans_tensorqtl_pheno"
#
# Requested IDs (gene_id in the cis/trans CSVs) are matched in two ways:
#   1. verbatim against the BED's 4th column (APA site / Splice intron IDs, or ENSG IDs);
#   2. the rest as gene symbols, through the GTF to Ensembl IDs (Expr residual-CSV symbols).
# The GTF is read only when some IDs are left for step 2. Directly matched rows keep their
# BED ID; GTF-matched rows are relabelled with the symbol, as before.


suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)

# Config mode: Rscript 01c_... --config <config.yaml> --analysis Expr|APA|Splice
# reads <Analysis>_QTLs: tensorqtl_bed_file, lm_cis, lm_trans, tensorqtl_pheno_subset,
# and gene_annot_file (top level). Positional mode (5 paths) is unchanged.
if (length(args) && args[1] == "--config") {
  if (length(args) < 2L) stop("Pass --config <config.yaml> [--analysis Expr|APA|Splice]", call. = FALSE)
  local({
    here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    cands <- c(if (length(here)) dirname(normalizePath(here[1])), "GWAS_leadvar_coloc_SMR", ".")
    f <- file.path(cands, "leadvar_config.R"); f <- f[file.exists(f)]
    if (!length(f)) stop("leadvar_config.R not found", call. = FALSE)
    source(f[1], local = globalenv())
  })
  cfg <- leadvar_read_config(args[2])
  analysis <- if (length(args) >= 4L && args[3] == "--analysis") args[4] else "Expr"
  analysis <- unname(LEADVAR_ANALYSES[tolower(analysis)])
  if (is.na(analysis)) stop("--analysis supports Expr, APA or Splice", call. = FALSE)
  q <- cfg[[paste0(analysis, "_QTLs")]]
  if (is.null(q)) stop("Config has no ", analysis, " block", call. = FALSE)
  need <- c("tensorqtl_bed_file", "lm_cis", "lm_trans", "tensorqtl_pheno_subset")
  miss <- need[vapply(need, function(k) is.null(q[[k]]), logical(1))]
  if (length(miss)) stop(analysis, " block is missing: ", paste(miss, collapse = ", "), call. = FALSE)
  gtf <- q$gene_annot_file %||% cfg$gene_annot_file
  if (is.null(gtf)) stop("gene_annot_file is required", call. = FALSE)
  args <- c(q$tensorqtl_bed_file, q$lm_cis, q$lm_trans, gtf, q$tensorqtl_pheno_subset)
}

if (length(args) != 5L) {
  stop(
    paste(
      "Usage: Rscript 01c_LeadVariants_BF_significant_tensorqtls.R",
      "input.bed.gz cis.csv trans.csv annotation.gtf output.pheno.txt.gz"
    ),
    call. = FALSE
  )
}

bed_file <- args[1]
csv_files <- c(cis = args[2], trans = args[3])
gtf_file <- args[4]
output_file <- args[5]

for (path in args[1:4]) {
  if (!file.exists(path)) stop("File not found: ", path)
}

if (!grepl("\\.pheno\\.txt\\.gz$", output_file, ignore.case = TRUE)) {
  stop("Output filename must end with .pheno.txt.gz")
}

report_file <- sub(
  "\\.pheno\\.txt\\.gz$", "_mapping_report.csv",
  output_file, ignore.case = TRUE
)

dir.create(
  dirname(output_file),
  recursive = TRUE,
  showWarnings = FALSE
)

read_text <- function(path) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzfile(path, "rt")
  } else {
    file(path, "rt")
  }

  on.exit(close(con))
  readLines(con, warn = FALSE)
}

get_attribute <- function(attributes, key) {
  pattern <- paste0('(?:^|;)[[:space:]]*', key, ' "([^"]+)"')
  matches <- regmatches(
    attributes,
    regexec(pattern, attributes, perl = TRUE)
  )

  vapply(matches, function(x) {
    if (length(x) >= 2L) x[2] else NA_character_
  }, character(1))
}

# Combine requested symbols, retaining their cis/trans membership.
requested <- rbindlist(lapply(names(csv_files), function(source) {
  x <- fread(csv_files[[source]], na.strings = NULL)

  if (!"gene_id" %in% names(x)) {
    stop("Missing gene_id column: ", csv_files[[source]])
  }

  symbols <- trimws(as.character(x$gene_id))
  symbols <- unique(symbols[!is.na(symbols) & nzchar(symbols)])

  data.table(
    gene_name = symbols,
    source = rep(source, length(symbols))
  )
}))

requested <- requested[
  , .(source = paste(sort(unique(source)), collapse = ";")),
  by = gene_name
]

if (!nrow(requested)) stop("No gene symbols found.")

# IDs present verbatim in the BED's 4th column need no GTF lookup.
bed_feature_ids <- fread(
  text = read_text(bed_file), sep = "\t", header = TRUE, select = 4L,
  colClasses = "character", na.strings = NULL, check.names = FALSE
)[[1L]]
direct_ids <- intersect(requested$gene_name, bed_feature_ids)
gtf_symbols <- setdiff(requested$gene_name, direct_ids)
message("Requested IDs found verbatim in BED: ", length(direct_ids),
        " | left for GTF symbol lookup: ", length(gtf_symbols))
rm(bed_feature_ids)

annotation <- data.table(ensembl_id = character(0), gene_name = character(0))
if (length(gtf_symbols)) {
# Read GTF gene annotations.
message("Reading GTF...")
gtf_lines <- read_text(gtf_file)
gtf_lines <- gtf_lines[
  !startsWith(gtf_lines, "#") &
    grepl("^[^\t]*\t[^\t]*\tgene\t", gtf_lines)
]

if (!length(gtf_lines)) stop("No gene records found in GTF.")

gtf <- fread(
  text = gtf_lines,
  sep = "\t",
  header = FALSE,
  quote = "",
  select = 9L,
  col.names = "attributes"
)
rm(gtf_lines)

annotation <- unique(data.table(
  ensembl_id = sub(
    "\\.[0-9]+$", "",
    get_attribute(gtf$attributes, "gene_id")
  ),
  gene_name = get_attribute(gtf$attributes, "gene_name")
))

annotation <- annotation[
  !is.na(ensembl_id) & !is.na(gene_name) & nzchar(gene_name)
]
rm(gtf)
}

selected_mapping <- annotation[
  gene_name %in% gtf_symbols
]

conflicts <- selected_mapping[
  , .(n_symbols = uniqueN(gene_name)), by = ensembl_id
][n_symbols > 1L]

if (nrow(conflicts)) {
  stop(
    "Multiple requested symbols map to the same Ensembl ID: ",
    paste(conflicts$ensembl_id, collapse = ", ")
  )
}

# Read expression BED.
message("Reading expression BED...")
expression <- fread(
  text = read_text(bed_file),
  sep = "\t",
  header = TRUE,
  colClasses = "character",
  na.strings = NULL,
  check.names = FALSE
)

if (ncol(expression) < 5L) stop("Expected BED columns: chromosome, start, end, gene_id, samples...")
if (names(expression)[4L] != "gene_id") {
  if ("gene_id" %in% names(expression)) stop("BED has gene_id, but not as its 4th column.")
  message("BED 4th column '", names(expression)[4L], "' used as gene_id")
  setnames(expression, 4L, "gene_id")
}

bed_ids <- sub("\\.[0-9]+$", "", expression$gene_id)

# Select each input BED row once, preserving input order: verbatim ID matches first,
# then GTF symbol matches for the IDs that were not found verbatim.
direct_idx <- which(expression$gene_id %in% direct_ids)
gtf_idx <- setdiff(which(bed_ids %in% selected_mapping$ensembl_id), direct_idx)
indices <- sort(c(direct_idx, gtf_idx))
extracted <- copy(expression[indices])

relabel <- indices %in% gtf_idx
extracted[relabel, gene_id := selected_mapping$gene_name[
  match(bed_ids[indices[relabel]], selected_mapping$ensembl_id)
]]

# Build one mapping report.
report <- rbindlist(lapply(requested$gene_name, function(symbol) {
  mapped <- selected_mapping[
    gene_name == symbol, unique(ensembl_id)
  ]
  present <- intersect(mapped, bed_ids)

  status <- if (symbol %in% direct_ids) {
    "matched_direct"
  } else if (!length(mapped)) {
    "not_in_gtf"
  } else if (!length(present)) {
    "not_in_bed"
  } else if (length(present) > 1L) {
    "multiple_bed_matches"
  } else {
    "matched"
  }

  data.table(
    gene_name = symbol,
    source = requested[gene_name == symbol, source],
    ensembl_ids = paste(mapped, collapse = ";"),
    bed_gene_ids = if (symbol %in% direct_ids) symbol else paste(
      unique(expression$gene_id[bed_ids %in% present]),
      collapse = ";"
    ),
    status = status
  )
}))

# Write gene_id and sample columns only, so TensorQTL skips distance-based cis filtering.
write_gzip_pheno <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con))
  write.table(
    as.data.frame(x),
    file = con,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )
}

# BED layout must be chromosome, start, end, gene_id, then samples.
if (ncol(extracted) < 5L || names(extracted)[4L] != "gene_id") {
  stop("Expected BED columns: chromosome, start, end, gene_id, samples...")
}

phenotypes <- extracted[, seq.int(4L, ncol(extracted)), with = FALSE]
write_gzip_pheno(phenotypes, output_file)
fwrite(report, report_file)

message("Requested unique IDs: ", nrow(requested), " (", length(direct_ids), " verbatim, ",
        length(gtf_symbols), " via GTF)")
message("Extracted phenotype rows: ", nrow(phenotypes))
message("Phenotypes: ", output_file)
message("Mapping report: ", report_file)