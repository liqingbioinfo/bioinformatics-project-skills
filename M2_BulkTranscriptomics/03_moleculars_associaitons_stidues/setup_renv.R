#!/usr/bin/env Rscript
# setup_renv.R -- create (or restore) this folder's R environment with renv.
#
#   Rscript setup_renv.R            # restore from renv.lock if it lists the PWAS packages; otherwise
#                                   # install them, then snapshot a full renv.lock (commit it afterwards)
#   Rscript setup_renv.R --update   # install the packages again and rewrite renv.lock
#
# Run it from this folder (the renv project root). It creates renv/ and .Rprofile, so every later
# `Rscript 2_pwas_models.R ...` run from here activates the same library automatically.
# Needs internet access to CRAN (a login node, or a compute node with a proxy). On ACCRE/Compute Canada,
# `module load r` first (the committed lock was made with R 4.5.0; a different R only gives a warning).
#
# Packages: glmnet, data.table, dplyr, yaml, DBI, RSQLite (stages 2-3); ACAT is optional (stage 5 falls back
# to an internal equal-weight implementation when it is absent).

args <- commandArgs(trailingOnly = TRUE)
update <- "--update" %in% args
repos <- c(CRAN = "https://cloud.r-project.org")
required <- c("glmnet", "data.table", "dplyr", "yaml", "DBI", "RSQLite")

if (!file.exists("renv.lock") && !file.exists("2_pwas_models.R")) {
  stop("run this from the 03 folder (the one containing 2_pwas_models.R and renv.lock)", call. = FALSE)
}
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = repos)

# package names recorded in renv.lock (plain-text scan, so no extra package is needed)
lock_pkgs <- character(0)
if (file.exists("renv.lock")) {
  txt <- paste(readLines("renv.lock", warn = FALSE), collapse = "\n")
  hits <- regmatches(txt, gregexpr('"Package"\\s*:\\s*"[^"]+"', txt))[[1]]
  lock_pkgs <- sub('.*"([^"]+)"$', "\\1", hits)
}
locked <- all(required %in% lock_pkgs)

if (locked && !update) {
  message("renv.lock lists the PWAS packages: restoring")
  renv::init(bare = TRUE, restart = FALSE)          # creates renv/ and .Rprofile, keeps renv.lock
  renv::restore(prompt = FALSE)
} else {
  message("installing the PWAS packages and writing a full renv.lock")
  renv::init(bare = TRUE, restart = FALSE)
  renv::install(required, prompt = FALSE)
  tryCatch(renv::install("yaowuliu/ACAT", prompt = FALSE),
           error = function(e) message("ACAT not installed (optional): ", conditionMessage(e)))
  # the project library holds only renv, these packages and their dependencies, so snapshot everything in it
  renv::snapshot(type = "all", prompt = FALSE)
  message("wrote renv.lock: commit renv.lock, renv/activate.R, renv/settings.json and .Rprofile")
}

ok <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
if (!all(ok)) stop("missing after setup: ", paste(required[!ok], collapse = ", "), call. = FALSE)
message("PWAS R environment ready (", R.version.string, ")")
