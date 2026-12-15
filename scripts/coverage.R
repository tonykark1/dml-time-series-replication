# Line coverage of R/ by tests/run_tests.R. Writes the rounded percentage to coverage-pct.txt.
Sys.setenv(DML_SKIP_SOURCE = "1")
src <- list.files("R", "[.][Rr]$", full.names = TRUE)
cov <- covr::file_coverage(src, "tests/run_tests.R")
pct <- covr::percent_coverage(cov)
cat(sprintf("Coverage: %.1f%%\n", pct))
writeLines(as.character(round(pct)), "coverage-pct.txt")
