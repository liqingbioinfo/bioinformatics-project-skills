# ------------------------------------------------------------------------------
# Shared configuration reader for the GWAS lead-variant -> molecular QTL -> coloc /
# SMR-HEIDI workflow. Every R step calls leadvar_read_config() instead of
# yaml::read_yaml(), so one project-neutral YAML schema serves all projects.
#
# Two schemas are accepted:
#   1. Generic (recommended; see ../config/leadvar_coloc_smr.example.yaml)
#        GWAS_COHORTS:  list of cohorts (name, N_case/N_control/N_total, lead_variants,
#                       dir, pattern, ld_reference)
#        QTL_ANALYSES:  Expr / APA / Splice blocks, each with phenotype_file, genotype,
#                       output and coloc/SMR settings
#   2. Project schema used by the original CRA analyses (ASSOCIATION_DEFAULTS$gwas,
#      <Analysis>_QTLs blocks, smr_ld_<cohort> keys, TWAS/APAWAS/ASWAS blocks).
# The generic keys are translated into the project keys the step scripts read;
# keys already present in the YAML are never overwritten.
#
# Provenance: Qing (Leah) Li, 2026-12 (generalization of the CRA project workflow).
# ------------------------------------------------------------------------------

LEADVAR_ANALYSES <- c(expr = "Expr", apa = "APA", splice = "Splice")

leadvar_normalize_config <- function(cfg) {
    `%||%` <- function(a, b) if (is.null(a)) b else a
    # ---- GWAS cohorts ---------------------------------------------------------
    cohorts <- cfg$GWAS_COHORTS
    if (!is.null(cohorts)) {
        if (!is.list(cohorts) || !length(cohorts)) stop("GWAS_COHORTS must be a non-empty list")
        names_ok <- vapply(cohorts, function(x) is.character(x$name) && nzchar(x$name), logical(1))
        if (!all(names_ok)) stop("Every GWAS_COHORTS entry needs a name")
        if (is.null(cfg$ASSOCIATION_DEFAULTS$gwas)) {
            cfg$ASSOCIATION_DEFAULTS <- cfg$ASSOCIATION_DEFAULTS %||% list()
            cfg$ASSOCIATION_DEFAULTS$gwas <- cohorts
        }
        for (x in cohorts) {
            key <- paste0("smr_ld_", tolower(x$name))
            if (!is.null(x$ld_reference) && is.null(cfg[[key]])) cfg[[key]] <- x$ld_reference
        }
    }
    # ---- molecular QTL analyses ---------------------------------------------
    analyses <- cfg$QTL_ANALYSES
    if (!is.null(analyses)) {
        unknown <- setdiff(tolower(names(analyses)), names(LEADVAR_ANALYSES))
        if (length(unknown))
            stop("QTL_ANALYSES supports Expr (any gene-level phenotype: RNA or protein), ",
                 "APA and Splice; unknown: ", paste(unknown, collapse = ", "))
        for (nm in names(analyses)) {
            a <- unname(LEADVAR_ANALYSES[tolower(nm)])
            block <- analyses[[nm]]
            # Expr reads phenotype_file directly; APA/Splice read it as a tensorQTL BED.
            if (!is.null(block$phenotype_file) && a != "Expr")
                block$tensorqtl_bed_file <- block$tensorqtl_bed_file %||% block$phenotype_file
            # qtl_source is the generic name for tensorqtl_gwasloci_trans_parquet.
            if (!is.null(block$qtl_source))
                block$tensorqtl_gwasloci_trans_parquet <-
                    block$tensorqtl_gwasloci_trans_parquet %||% block$qtl_source
            if (!is.null(cfg$SOFTWARE$plink2)) {
                block$smr <- block$smr %||% list()
                block$smr$plink2_bin <- block$smr$plink2_bin %||% cfg$SOFTWARE$plink2
            }
            qname <- paste0(a, "_QTLs")
            if (is.null(cfg[[qname]])) cfg[[qname]] <- block
        }
    }
    cfg
}

leadvar_read_config <- function(path) {
    if (!file.exists(path)) stop("Config not found: ", path)
    leadvar_normalize_config(yaml::read_yaml(path))
}

# GWAS cohort list in either schema, named by cohort.
leadvar_gwas_specs <- function(cfg) {
    specs <- cfg$ASSOCIATION_DEFAULTS$gwas
    if (!length(specs)) stop("Config has no GWAS cohorts (GWAS_COHORTS or ASSOCIATION_DEFAULTS$gwas)")
    nm <- vapply(specs, function(x) x$name %||% NA_character_, character(1))
    if (anyNA(nm) || anyDuplicated(nm)) stop("GWAS cohorts need unique names")
    names(specs) <- nm
    specs
}
`%||%` <- function(a, b) if (is.null(a)) b else a
