# Read-only audit of the published tables, run from the Italian repository.
# No estimators, external downloads or project libraries are loaded.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
greek <- if (length(args)) args[1] else "../greece-bank-capital-dml"

source("scripts/verify_snapshot.R")
stopifnot(verify_snapshot()$B == 1000)
it <- read.csv("results/archive_residual_replay.csv")
stopifnot(nrow(it) == 45L, !anyDuplicated(it[c("outcome","horizon")]),
          # The serialized pair was rounded separately from the full-precision errors.
          max(abs(it$published - it$replayed)) < 2e-14,
          max(abs(as.matrix(it[c("coefficient_error","lower_error","upper_error")]))) < 1e-14)
checks <- read.csv("results/replication_check.csv")
fresh <- subset(checks, mode == "glmnet_archive" & metric == "coefficient")
bias <- subset(checks, mode == "archive_compatible_R" & metric == "bias_pct")
stopifnot(nrow(fresh) == 45L, !anyDuplicated(fresh$target),
          round(max(abs(fresh$published - fresh$reproduced)), 5) == 0.01843,
          nrow(bias) == 90L, !anyDuplicated(bias$target),
          sum(abs(bias$published - bias$reproduced) <= 1.96 * bias$mcse) == 80L)
message("Italy: 45 second-stage matches, maximum fresh gap 0.01843, 80/90 bias comparisons within MC error.")

# Check the archived input tables before reconstructing coverage from individual draws.
baseline <- read.csv(file.path(greek, "results/reproduction_baseline.csv"))
files <- c("simulation_draws.csv", "simulation_summary.csv", "estimates.csv")
stopifnot(identical(baseline$file, paste0("results/", files)),
          identical(unname(tools::md5sum(file.path(greek, baseline$file))), baseline$md5))
draws <- read.csv(file.path(greek, baseline$file[1]))
main <- subset(draws, method == "rcf_gold")
stopifnot(nrow(draws) == 7000L, all(main$status == "ok"),
          !anyDuplicated(main[c("n","replication")]),
          all(main$covered == (abs(main$estimate - 0.5) <= qnorm(0.975) * main$se)))
for (n0 in c(40, 200)) {
  block <- main[main$n == n0, ]
  stopifnot(setequal(block$replication, 1:500),
            sum(block$covered) == if (n0 == 40) 415L else 429L)
}
est <- read.csv(file.path(greek, baseline$file[3]))
placebo <- subset(est, outcome == "gdp_placebo" & method == "main_rcf_gold" & horizon == -1)
last <- subset(est, outcome == "gdp" & method == "main_rcf_gold" & horizon == 4)
stopifnot(nrow(placebo) == 1L, round(placebo$effect_50bp, 2) == -0.35,
          placebo$upper < 0, nrow(last) == 1L, last$status == "infeasible")
message("Greece: placebo -0.35%, coverage 415/500 and 429/500, main GDP horizon 4 infeasible.")
