source("scripts/load.R")
spec <- empirical_spec(); archive <- "sources/official/replication-package"
rows <- list()
add <- function(domain,target,metric,published,reproduced,source,mode,mcse=NA_real_,B=NA_integer_) {
  rows[[length(rows)+1L]] <<- data.frame(domain=domain,target=target,metric=metric,
    published=published,reproduced=reproduced,
    absolute_discrepancy=abs(reproduced-published),
    relative_discrepancy=ifelse(is.na(published)|published==0,NA_real_,abs(reproduced-published)/abs(published)),
    signed_discrepancy=reproduced-published,mcse=mcse,B=B,source=source,mode=mode,
    status=ifelse(is.na(published),"no_published_target",ifelse(abs(reproduced-published)<1e-8,
      "numerical_match",ifelse(is.finite(mcse)&abs(reproduced-published)<=1.96*mcse,
                              "within_own_95pct_MC_error","discrepancy"))))
}
replay <- list(); diagnostics <- list()
for(outcome in spec$outcomes) {
  base <- file.path(archive,"results/estimation/calibration_goldi",outcome,"results")
  target <- read.csv(file.path(base,"estimation_results_scaled.csv"))
  for(mode in c("archive","strict")) {
    all_irfs <- read.csv(paste0("results/empirical_",mode,".csv"))
    reproduced <- all_irfs[all_irfs$outcome==outcome,]
    for(h in 0:8) for(metric in c("coefficient","lower","upper")) {
      official_name <- c(coefficient="Coefficient",lower="CI_Lower_95",upper="CI_Upper_95")[[metric]]
      add("empirical",paste(outcome,h,sep="_h"),metric,target[[official_name]][h+1L],
        reproduced[[metric]][h+1L],"Zenodo archived Figure 2 CSV",paste0("glmnet_",mode))
    }
  }
  # Isolation check only: authors' residuals are inputs here, never counted as R nuisance reproduction.
  ar <- read.csv(file.path(base,"estimation_residuals.csv"))
  expected <- read.csv(file.path(base,"estimation_results.csv"))
  for(h in 0:8) {
    z <- stage_two(list(y=ar[[paste0("outcome_residual_h",h)]],d=ar$treatment_residual),
                   make_folds(nrow(ar),6),TRUE,h,"paper")
    replay[[length(replay)+1L]] <- data.frame(outcome=outcome,horizon=h,
      published=expected$Coefficient[h+1L],replayed=z$theta,
      coefficient_error=abs(z$theta-expected$Coefficient[h+1L]),
      lower_error=abs(z$lower-expected$CI_Lower_95[h+1L]),
      upper_error=abs(z$upper-expected$CI_Upper_95[h+1L]))
  }
  obj <- readRDS(paste0("results/fit_archive_",gsub("[^A-Za-z0-9]","_",outcome),".rds"))
  cumulative <- 0
  for(h in 0:8) {
    cumulative <- cumulative+obj$fit$residuals[[h+1L]]$y
    diagnostics[[length(diagnostics)+1L]] <- data.frame(outcome=outcome,horizon=h,
      treatment_residual_rmse=sqrt(mean((obj$fit$residuals[[h+1L]]$d-ar$treatment_residual)^2)),
      cumulative_outcome_residual_rmse=sqrt(mean((cumulative-ar[[paste0("outcome_residual_h",h)]])^2)))
  }
}
write.csv(do.call(rbind,replay),"results/archive_residual_replay.csv",row.names=FALSE)
write.csv(do.call(rbind,diagnostics),"results/nuisance_discrepancies.csv",row.names=FALSE)
mc <- read.csv("results/simulation_summary.csv")
references <- c(rcf_goldilocks="102_properties_rcf_goldi_svar_mispecified",
  rcf_rmse="202_properties_rcf_rmse_svar_mispecified",nlo_rmse="302_properties_nlo_rmse_svar_mispecified")
official <- list()
for(method in names(references)) {
  tab <- read.csv(file.path(archive,"results/simulations",references[[method]],"summary.csv"))
  tab$T <- tab$T-1L; tab$method <- method; official[[method]] <- tab
}
asymp <- read.csv(file.path(archive,"results/simulations/502_asymptotic_rcf_svar_mispecified/summary.csv"))
asymp$T <- asymp$T-1L; asymp$method <- "rcf_rmse"
official[["asymp"]] <- asymp
targets <- do.call(rbind,lapply(official,function(x) x[,c("T","K","method","mean_bias_pct","mean_bias","coverage_95","std_estimate")]))
write.csv(targets,"results/official_simulation_targets.csv",row.names=FALSE)
for(i in seq_len(nrow(targets))) {
  t <- targets[i,]; r <- mc[mc$T==t$T & mc$K==t$K & mc$method==t$method,]
  stopifnot(nrow(r)==1L)
  id <- paste0("T",t$T,"_K",t$K,"_",t$method)
  for(metric in c("bias_pct","coverage")) {
    ref <- if(metric=="bias_pct") t$mean_bias_pct else t$coverage_95
    se <- if(metric=="bias_pct") 200*r$bias_mcse else r$coverage_mcse
    add("simulation",id,metric,ref,r[[metric]],"Zenodo 10000-MC summary", "archive_compatible_R",se,r$B)
    # Published table entries are rounded to one decimal percentage point.
    add("simulation",id,metric,round(if(metric=="coverage") 100*ref else ref,1),
      if(metric=="coverage") 100*r[[metric]] else r[[metric]],
      if(t$T==1000) "Paper Table 1" else "Paper Table 2","printed_table_units",
      if(metric=="coverage") 100*se else se,r$B)
  }
  add("simulation",id,"signed_bias",t$mean_bias,r$bias,"Zenodo 10000-MC summary", "archive_compatible_R",r$bias_mcse,r$B)
}
write.csv(do.call(rbind,rows),"results/replication_check.csv",row.names=FALSE)
# Paired extension contrasts with common HAC and identical innovations.
raw <- subset(read.csv("results/simulation_draws.csv"),K==6L)
ref <- subset(raw,method=="rcf_goldilocks_common_hac")
ext <- list()
for(T0 in unique(raw$T)) for(method0 in setdiff(unique(raw$method),"rcf_goldilocks_common_hac")) {
  if(!grepl("common_hac",method0)) next
  a <- raw[raw$T==T0 & raw$method==method0,]; b <- ref[ref$T==T0,]
  a <- a[order(a$rep),]; b <- b[order(b$rep),]; stopifnot(identical(a$rep,b$rep))
  dc <- as.numeric(a$covered)-as.numeric(b$covered); de <- a$estimate-b$estimate
  ext[[length(ext)+1L]] <- data.frame(T=T0,method=method0,B=nrow(a),
    mean_estimate_difference=mean(de),difference_mcse=sd(de)/sqrt(length(de)),
    coverage_difference=mean(dc),coverage_difference_mcse=sd(dc)/sqrt(length(dc)))
}
write.csv(do.call(rbind,ext),"results/extension_paired.csv",row.names=FALSE)

