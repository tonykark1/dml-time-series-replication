# Cross-check the archived draws, summary, comparisons and report inputs.
verify_snapshot <- function() {
  source("R/monte_carlo.R", local=TRUE)
  draws <- read.csv("results/simulation_draws.csv")
  summary <- read.csv("results/simulation_summary.csv")
  runtime <- read.csv("results/simulation_runtime.csv")
  comp <- subset(read.csv("results/replication_check.csv"),domain=="simulation")
  B <- runtime$B
  stopifnot(length(B)==1L, all(summary$B==B), all(comp$B==B),
            all(draws$rep %in% seq_len(B)), !anyDuplicated(draws[c("T","K","method","rep")]))
  sort_rows <- function(x) x[order(x$T,x$K,x$method),]
  stopifnot(isTRUE(all.equal(sort_rows(summary),sort_rows(summarize_mc(draws)),
                             tolerance=1e-10,check.attributes=FALSE)))
  targets <- read.csv("results/official_simulation_targets.csv")
  id <- function(d) paste0("T",d$T,"_K",d$K,"_",d$method)
  stopifnot(!anyDuplicated(id(targets)),setequal(comp$target,id(targets)),
            all(table(comp$target)==5L), !anyDuplicated(comp[c("target","metric","mode")]))
  m <- summary[match(comp$target,id(summary)),]
  scale <- ifelse(comp$metric=="coverage" & comp$mode=="printed_table_units",100,1)
  expected <- ifelse(comp$metric=="coverage",m$coverage,
                     ifelse(comp$metric=="bias_pct",m$bias_pct,m$bias))
  stopifnot(all(abs(comp$reproduced-expected*scale)<1e-9))
  n <- sum(comp$status %in% c("numerical_match","within_own_95pct_MC_error"))
  message(n," of ",nrow(comp)," checks match or fall within the comparison interval, B = ",B)
  list(n=n,total=nrow(comp),B=B)
}
