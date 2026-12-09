#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Statistical fine-mapping of GWAS loci with SuSiE-RSS (summary statistics + LD reference).
#
# Usage:
#   Rscript run_finemap_susie.R --config config/finemap_susie.example.yaml
#
# Locus definition used in M1:
#   lead variant = index variant from LD clumping (smallest P in its clump, P < 5e-8, approximately
#                  independent of the other leads: r2 < 0.1 within 500 kb is recommended, see
#                  ../ld_clumping/);
#   locus        = lead +/- LOCUS.flank_bp (500 kb). Windows that overlap are merged into one
#                  region, so a signal is fine-mapped once even when it produced several leads.
#
# Per region:
#   1. GWAS variants in the window are matched to the LD reference by ID and position; position
#      mismatches (build or ID problems), strand-ambiguous SNPs and allele mismatches are dropped and
#      counted. Effects are aligned to the reference .bim A1 allele; z = BETA / SE.
#   2. LD (signed r) is computed with PLINK 1.9 (--r square --keep-allele-order) on the same alleles.
#   3. LD-mismatch diagnostics: susieR::estimate_s_rss (s near 0 = consistent; > ~0.2 is a warning)
#      and susieR::kriging_rss (variants whose z disagrees with the LD of their neighbours).
#   4. susieR::susie_rss(z, R, n, L, coverage, min_abs_corr) -> PIPs and credible sets (CS).
#
# Outputs (OUTPUT.dir/OUTPUT.prefix.*):
#   regions.tsv        one row per region: leads, QC counts, N, s, kriging flags, number of CS, status
#   credible_sets.tsv  one row per CS: size, purity, top variant and PIP, log10 BF, leads in the CS
#   pip.tsv            one row per variant: aligned z, PIP, CS membership, kriging flag
#   sessionInfo.txt
#
# Interpretation: a 95% CS contains a causal variant with ~95% probability under the model
# (at most L causal variants per region, LD reference matching the GWAS sample). An out-of-sample
# LD reference can create spurious or missed signals; check `s` and the kriging flags first.
# Provenance: Qing (Leah) Li, 2026-12. Methods: Wang et al. 2020 (SuSiE), Zou et al. 2022 (SuSiE-RSS).
# Validation status: written 2026-12, not yet run. End-to-end check with known causal variants:
# ../../worked_example/chr22_1000G_EUR/run_example.sh (public 1000G EUR chr22 genotypes, simulated trait).
# -----------------------------------------------------------------------------
suppressMessages({
  library(yaml)
  library(data.table)
  library(susieR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2 || args[1] != "--config") stop("Usage: Rscript run_finemap_susie.R --config <config.yaml>")
cfg <- yaml::read_yaml(args[2])
`%||%` <- function(x, y) if (is.null(x)) y else x
need <- function(x, what) if (is.null(x)) stop("Config is missing ", what, call. = FALSE) else x

out_dir <- need(cfg$OUTPUT$dir, "OUTPUT.dir"); prefix <- cfg$OUTPUT$prefix %||% "finemap"
tmp_dir <- file.path(out_dir, "tmp_ld"); dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
plink <- cfg$SOFTWARE$plink %||% "plink"
if (!nzchar(Sys.which(plink)) && !file.exists(plink)) stop("PLINK 1.9 not found: ", plink)
log_msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

flank   <- as.numeric(cfg$LOCUS$flank_bp %||% 5e5)
p_lead  <- as.numeric(cfg$LEAD_VARIANTS$p_threshold %||% 5e-8)
max_snps <- as.integer(cfg$LOCUS$max_snps %||% 10000)
in_sample <- isTRUE(cfg$REFERENCE_PANEL$in_sample)
S <- modifyList(list(L = 10, coverage = 0.95, min_abs_corr = 0.5, max_iter = 1000,
                     estimate_residual_variance = in_sample), cfg$SUSIE %||% list())
D <- modifyList(list(kriging_logLR = 2, kriging_abs_z = 2), cfg$DIAGNOSTICS %||% list())

norm_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)
fill_chrom <- function(template, chrom) gsub("{chrom}", chrom, template, fixed = TRUE)
complement <- function(x) chartr("ACGT", "TGCA", x)

# Read a whitespace table, tolerating the blank lines and repeated headers of concatenated
# PLINK .clumped files.
read_lenient <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines)]
  first <- strsplit(lines[1], "[[:space:]]+")[[1]][1]
  keep <- c(TRUE, sub("[[:space:]].*$", "", lines[-1]) != first)
  fread(text = paste(lines[keep], collapse = "\n"))
}
rename_cols <- function(dt, map, label) {
  map <- unlist(map)
  miss <- setdiff(unname(map), names(dt))
  if (length(miss)) stop(label, ": columns not found: ", paste(miss, collapse = ", "))
  setnames(dt, old = unname(map), new = names(map))
  dt
}

# ---- lead variants -> regions ----------------------------------------------------------------------
leads <- rename_cols(read_lenient(need(cfg$LEAD_VARIANTS$file, "LEAD_VARIANTS.file")),
                     need(cfg$LEAD_VARIANTS$columns, "LEAD_VARIANTS.columns"), "lead variants")
leads[, `:=`(CHR = norm_chr(CHR), BP = as.numeric(BP), P = as.numeric(P))]
n_leads_in <- nrow(leads)
leads <- unique(leads[is.finite(P) & P < p_lead], by = "SNP")
log_msg(n_leads_in, " lead rows read; ", nrow(leads), " with P < ", p_lead)
if (!nrow(leads)) stop("No lead variants with P < ", p_lead)

setorder(leads, CHR, BP)
leads[, `:=`(start = pmax(1, BP - flank), end = BP + flank)]
# Merge overlapping windows within a chromosome.
leads[, region_index := cumsum(c(TRUE, start[-1] > cummax(end)[-.N])), by = CHR]
regions <- leads[, .(start = min(start), end = max(end), lead_snps = paste(SNP, collapse = ";"),
                     n_leads = .N, min_lead_p = min(P)), by = .(CHR, region_index)]
regions[, region := sprintf("chr%s:%d-%d", CHR, as.integer(start), as.integer(end))]
excl <- cfg$LOCUS$exclude_regions %||% list()
regions[, excluded := ""]
for (e in excl) {
  hit <- regions$CHR == norm_chr(e$chr) & regions$start <= e$end & regions$end >= e$start
  regions[hit, excluded := e$label %||% "excluded"]
}
log_msg(nrow(regions), " region(s) after merging overlapping +/-", flank, " bp windows")

# ---- GWAS -----------------------------------------------------------------------------------------
gwas_cache <- list()
get_gwas <- function(chrom) {
  tmpl <- need(cfg$GWAS$file_template, "GWAS.file_template")
  path <- fill_chrom(tmpl, chrom)
  if (is.null(gwas_cache[[path]])) {
    g <- rename_cols(fread(path), need(cfg$GWAS$columns, "GWAS.columns"), path)
    g[, CHR := norm_chr(CHR)]
    num <- intersect(c("BP", "BETA", "SE", "P", "N"), names(g))
    for (k in num) set(g, j = k, value = suppressWarnings(as.numeric(g[[k]])))
    g[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
    g <- g[is.finite(BP) & is.finite(BETA) & is.finite(SE) & SE > 0]
    gwas_cache[[path]] <<- g
  }
  gwas_cache[[path]][CHR == chrom]
}

bim_cache <- list()
get_bim <- function(chrom) {
  key <- as.character(chrom)
  if (is.null(bim_cache[[key]])) {
    b <- fread(paste0(fill_chrom(need(cfg$REFERENCE_PANEL$bfile_template, "REFERENCE_PANEL.bfile_template"), chrom), ".bim"),
               header = FALSE, col.names = c("CHR", "SNP", "CM", "BP", "R1", "R2"))
    b[, `:=`(R1 = toupper(R1), R2 = toupper(R2))]
    b <- b[!(duplicated(SNP) | duplicated(SNP, fromLast = TRUE))]   # duplicated IDs cannot be matched
    bim_cache[[key]] <<- b
  }
  bim_cache[[key]]
}

# Align GWAS effects to the reference .bim A1 (R1). Returns the aligned table and QC counts.
harmonize <- function(g, bim) {
  x <- merge(g, bim[, .(SNP, BP_ref = BP, R1, R2)], by = "SNP")
  n_in_ref <- nrow(x)
  pos_mismatch <- x$BP != x$BP_ref
  x <- x[!pos_mismatch]
  ambiguous <- paste0(x$A1, x$A2) %in% c("AT", "TA", "CG", "GC")
  same <- (x$A1 == x$R1 & x$A2 == x$R2) | (complement(x$A1) == x$R1 & complement(x$A2) == x$R2)
  flip <- (x$A1 == x$R2 & x$A2 == x$R1) | (complement(x$A1) == x$R2 & complement(x$A2) == x$R1)
  drop_amb <- !isFALSE(cfg$HARMONIZATION$drop_ambiguous)
  keep <- (same | flip) & !(drop_amb & ambiguous)
  x[, BETA_aligned := ifelse(flip & !same, -BETA, BETA)]
  list(x = x[keep], counts = c(n_in_ref = n_in_ref, n_pos_mismatch = sum(pos_mismatch),
                               n_ambiguous_dropped = if (drop_amb) sum(ambiguous) else 0L,
                               n_allele_mismatch = sum(!(same | flip))))
}

# Signed LD matrix for the given SNPs, in reference-panel order (PLINK 1.9).
ld_matrix <- function(snps, chrom, tag) {
  p <- file.path(tmp_dir, tag)
  writeLines(snps, paste0(p, ".snps"))
  bfile <- fill_chrom(cfg$REFERENCE_PANEL$bfile_template, chrom)
  st <- system2(plink, c("--bfile", bfile, "--extract", paste0(p, ".snps"), "--keep-allele-order",
                         "--maf", cfg$REFERENCE_PANEL$min_maf %||% 0.001,
                         "--r", "square", "spaces", "--write-snplist", "--out", p),
                stdout = FALSE, stderr = FALSE)
  if (st != 0 || !file.exists(paste0(p, ".ld")))
    stop("PLINK LD computation failed; see ", p, ".log")
  ids <- readLines(paste0(p, ".snplist"))
  R <- as.matrix(fread(paste0(p, ".ld"), header = FALSE))
  dimnames(R) <- list(ids, ids)
  bad <- apply(R, 1, function(r) any(!is.finite(r)))
  R[!bad, !bad, drop = FALSE]
}

empty_cs <- data.table()
fit_region <- function(reg) {
  chrom <- reg$CHR
  row <- data.table(region = reg$region, CHR = chrom, start = reg$start, end = reg$end,
                    lead_snps = reg$lead_snps, n_leads = reg$n_leads, min_lead_p = reg$min_lead_p,
                    n_gwas = NA_integer_, n_in_ref = NA_integer_, n_pos_mismatch = NA_integer_,
                    n_ambiguous_dropped = NA_integer_, n_allele_mismatch = NA_integer_,
                    n_used = NA_integer_, N = NA_real_, s_ld_mismatch = NA_real_,
                    n_kriging_flagged = NA_integer_, n_cs = NA_integer_, converged = NA,
                    status = "")
  if (nzchar(reg$excluded)) { row$status <- paste0("skipped: ", reg$excluded); return(list(row = row)) }
  g <- get_gwas(chrom)[BP >= reg$start & BP <= reg$end]
  g <- unique(g[order(P)], by = "SNP")
  row$n_gwas <- nrow(g)
  h <- harmonize(g, get_bim(chrom))
  for (k in names(h$counts)) row[[k]] <- h$counts[[k]]
  x <- h$x
  if (nrow(x) > max_snps) { row$status <- paste0("skipped: ", nrow(x), " variants > LOCUS.max_snps"); return(list(row = row)) }
  if (nrow(x) < 2) { row$status <- "skipped: < 2 harmonized variants"; return(list(row = row)) }
  R <- ld_matrix(x$SNP, chrom, gsub("[^A-Za-z0-9]", "_", reg$region))
  x <- x[match(rownames(R), SNP)]
  z <- x$BETA_aligned / x$SE
  n <- if ("N" %in% names(x) && any(is.finite(x$N))) median(x$N, na.rm = TRUE) else as.numeric(need(cfg$GWAS$N, "GWAS.N (or an N column)"))
  row$n_used <- nrow(x); row$N <- n

  s <- estimate_s_rss(z, R, n = n)
  kr <- kriging_rss(z, R, n = n, s = s)$conditional_dist
  flagged <- kr$logLR > D$kriging_logLR & abs(kr$z) > D$kriging_abs_z
  row$s_ld_mismatch <- s; row$n_kriging_flagged <- sum(flagged)

  fit <- susie_rss(z = z, R = R, n = n, L = S$L, coverage = S$coverage, min_abs_corr = S$min_abs_corr,
                   estimate_residual_variance = isTRUE(S$estimate_residual_variance),
                   max_iter = S$max_iter)
  row$converged <- isTRUE(fit$converged)
  cs <- fit$sets$cs
  row$n_cs <- length(cs)
  row$status <- if (row$converged) "ok" else "ok: not converged (raise SUSIE.max_iter)"
  lead_ids <- strsplit(reg$lead_snps, ";", fixed = TRUE)[[1]]

  pip <- data.table(region = reg$region, SNP = x$SNP, CHR = chrom, BP = x$BP, A1 = x$R1, A2 = x$R2,
                    BETA_aligned = x$BETA_aligned, SE = x$SE, P = x$P, z = z, PIP = fit$pip,
                    CS = NA_character_, is_lead = x$SNP %in% lead_ids, kriging_flag = flagged)
  cs_tab <- empty_cs
  if (length(cs)) {
    cs_tab <- rbindlist(lapply(seq_along(cs), function(i) {
      idx <- cs[[i]]; lab <- names(cs)[i]
      pip[idx, CS := ifelse(is.na(CS), lab, paste(CS, lab, sep = ","))]
      top <- idx[which.max(fit$pip[idx])]
      eff <- fit$sets$cs_index[i]
      data.table(region = reg$region, CS = lab, cs_size = length(idx),
                 coverage = fit$sets$coverage[i],
                 min_abs_corr = fit$sets$purity[i, "min.abs.corr"],
                 mean_abs_corr = fit$sets$purity[i, "mean.abs.corr"],
                 cs_log10bf = fit$lbf[eff] / log(10),
                 top_snp = x$SNP[top], top_bp = x$BP[top], top_pip = fit$pip[top],
                 leads_in_cs = paste(intersect(lead_ids, x$SNP[idx]), collapse = ";"),
                 snps = paste(x$SNP[idx], collapse = ";"))
    }))
  }
  list(row = row, pip = pip, cs = cs_tab)
}

# ---- run ------------------------------------------------------------------------------------------
res <- lapply(seq_len(nrow(regions)), function(i) {
  reg <- regions[i]
  log_msg("Region ", i, "/", nrow(regions), ": ", reg$region, " (leads: ", reg$lead_snps, ")")
  out <- tryCatch(fit_region(reg), error = function(e) {
    list(row = data.table(region = reg$region, CHR = reg$CHR, start = reg$start, end = reg$end,
                          lead_snps = reg$lead_snps, status = paste("ERROR:", conditionMessage(e))))
  })
  log_msg("  ", out$row$status, if (!is.null(out$row$n_cs) && is.finite(out$row$n_cs))
          paste0("; ", out$row$n_used, " variants; ", out$row$n_cs, " credible set(s); s = ",
                 signif(out$row$s_ld_mismatch, 3)) else "")
  out
})

pfx <- file.path(out_dir, prefix)
fwrite(rbindlist(lapply(res, `[[`, "row"), fill = TRUE), paste0(pfx, ".regions.tsv"), sep = "\t")
fwrite(rbindlist(lapply(res, `[[`, "cs"), fill = TRUE), paste0(pfx, ".credible_sets.tsv"), sep = "\t")
fwrite(rbindlist(lapply(res, `[[`, "pip"), fill = TRUE), paste0(pfx, ".pip.tsv.gz"), sep = "\t")
writeLines(c(paste("config:", normalizePath(args[2])), capture.output(sessionInfo())), paste0(pfx, ".sessionInfo.txt"))
if (!isTRUE(cfg$OUTPUT$keep_ld)) unlink(tmp_dir, recursive = TRUE)
n_err <- sum(startsWith(vapply(res, function(r) r$row$status, ""), "ERROR"))
log_msg("Done: ", pfx, ".{regions,credible_sets}.tsv, .pip.tsv.gz", if (n_err) paste0(" (", n_err, " region(s) failed)") else "")
if (n_err) quit(status = 1)
