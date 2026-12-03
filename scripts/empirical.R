source("scripts/load.R")
spec <- empirical_spec()
for(mode in c("archive","strict")) {
  results <- list()
  for(outcome in spec$outcomes) {
    cat("Empirical:",mode,outcome,"\n")
    dat <- prepare_empirical(outcome,mode)
    result <- local_projection_dml(dat,strict=mode=="strict")
    irf <- result$irf; irf$outcome <- outcome; irf$mode <- mode
    results[[outcome]] <- irf
    name <- gsub("[^A-Za-z0-9]","_",outcome)
    write.csv(result$calibration$profiles,paste0("results/tuning_",mode,"_",name,".csv"),row.names=FALSE)
    saveRDS(list(data=dat,fit=result),paste0("results/fit_",mode,"_",name,".rds"))
  }
  irfs <- do.call(rbind,results)
  normalization <- .5/(results[["Tier 1 capital"]]$coefficient[1]-results[["Risk-weighted assets"]]$coefficient[1])
  stopifnot(is.finite(normalization),normalization>0)
  irfs$normalization <- normalization
  scale <- normalization*ifelse(irfs$outcome=="PNFC_Spread",100,1)
  irfs$raw_coefficient <- irfs$coefficient
  for(j in c("coefficient","se","lower","upper")) irfs[[j]] <- irfs[[j]]*scale
  write.csv(irfs,paste0("results/empirical_",mode,".csv"),row.names=FALSE)
  print(irfs[irfs$outcome=="GDP_K2020",c("horizon","coefficient","lower","upper","n")])
}
