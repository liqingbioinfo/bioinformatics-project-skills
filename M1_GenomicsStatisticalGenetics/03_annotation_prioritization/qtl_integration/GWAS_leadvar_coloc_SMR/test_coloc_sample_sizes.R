# Rscript GWAS_leadvar_coloc_SMR/test_coloc_sample_sizes.R config/my_project.yaml
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "coloc.R"))

eur <- gwas_sample_sizes(list(name = "EUR", N_case = 20, N_control = 80, N_total = 100))
all <- gwas_sample_sizes(list(name = "ALL", N_case = 60, N_control = 140, N_total = 200))
stopifnot(eur$s == 0.2, all$s == 0.3)
matched <- list(BETA_g = c(0.1, 0.2), SE_g = c(0.01, 0.02), SNP_g = c("rs1", "rs2"))
for (counts in list(eur, all)) {
    ds <- coloc_gwas_dataset(matched, counts)
    stopifnot(ds$N == counts$N_total, ds$s == counts$N_case / counts$N_total,
              ds$type == "cc", identical(ds$beta, matched$BETA_g),
              identical(ds$varbeta, matched$SE_g^2))
}
for (bad in list(
    list(name = "EUR", N_case = 20, N_control = 80),
    list(name = "EUR", N_case = -1, N_control = 80, N_total = 79),
    list(name = "EUR", N_case = 20, N_control = 80, N_total = 101),
    list(name = "EUR", N_case = NA, N_control = 80, N_total = 100))) {
    stopifnot(inherits(try(gwas_sample_sizes(bad), silent = TRUE), "try-error"))
}

# Quantitative GWAS: N_total + sdY, no case fraction
q <- gwas_sample_sizes(list(name = "QT", type = "quant", N_total = 5000, sdY = 1))
dq <- coloc_gwas_dataset(matched, q)
stopifnot(dq$type == "quant", dq$N == 5000, dq$sdY == 1, is.null(dq$s))
stopifnot(inherits(try(gwas_sample_sizes(list(name = "QT", type = "quant")), silent = TRUE), "try-error"))

# Optional: check every cohort in a project YAML (generic or project schema).
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
    specs <- leadvar_gwas_specs(leadvar_read_config(args[1]))
    for (cohort in names(specs)) {
        counts <- gwas_sample_sizes(specs[[cohort]])
        ds <- coloc_gwas_dataset(matched, counts)
        cat(cohort, ": type=", ds$type, ", N=", ds$N,
            if (!is.null(ds$s)) paste0(", s=", signif(ds$s, 6)) else "", "\n", sep = "")
    }
}
cat("Coloc GWAS sample-size checks passed\n")
