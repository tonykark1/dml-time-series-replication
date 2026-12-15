# Exports the archive-mode Italian GDP design (data, folds, penalty grid) for the scikit-learn cross-check.
# Run from the repository root: Rscript --vanilla scripts/crosscheck/export_gdp.R
source("R/data.R"); spec <- empirical_spec()
saved <- readRDS("results/fit_archive_GDP_K2020.rds")
dat <- saved$data; folds <- saved$fit$folds
zero <- function(i) as.integer(i) - 1L   # Python indices
out <- list(
  X = unname(dat$X), leads = unname(dat$leads), d = dat$d, code = dat$code,
  lambda = spec$lambda, S = spec$S, H = spec$H,
  folds = lapply(folds, function(f) list(main = zero(f$main), tune_train = zero(f$tune_train),
                                         tune_val = zero(f$tune_val), groups = lapply(f$groups, zero))),
  glmnet_raw = saved$fit$irf$coefficient)
dir.create("scripts/crosscheck/tmp", showWarnings = FALSE)
jsonlite::write_json(out, "scripts/crosscheck/tmp/gdp_design.json", digits = NA, auto_unbox = TRUE)
