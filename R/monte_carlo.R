# Archive uses RCF calibration for both RCF and NLO; paths are reused across methods.
simulate_estimators <- function(dat,K,extension=FALSE) {
  X <- dat$X; y <- dat$y; d <- dat$d; T <- length(y)
  keep <- seq_len((T%/%K)*K); X <- X[keep,,drop=FALSE]; y <- y[keep]; d <- d[keep]
  lambda <- seq(.1,1,length.out=10)
  rcf <- make_folds(nrow(X),K,"rcf")
  errors <- lapply(rcf,function(f) lapply(list(y,d),function(v) {
    pred <- lasso_predict(X,v,f$tune_train,f$tune_val,lambda,FALSE)
    sqrt(colMeans((pred-v[f$tune_val])^2))
  }))
  penalties <- lapply(c("goldilocks","rmse"),function(metric) {
    t(vapply(errors,function(pair) vapply(pair,function(e)
      lambda[if(metric=="rmse") which.min(e) else goldilocks_select(e)],numeric(1)),numeric(2)))
  })
  names(penalties) <- c("goldilocks","rmse")
  answers <- list()
  append_result <- function(res,folds,method,inference="archive_rcf") {
    z <- stage_two(res,folds,intercept=TRUE,inference=inference)
    cv <- if(T+1L<100L) qt(.975,T) else qnorm(.975)
    row <- data.frame(method=method,estimate=z$theta,se=z$se,
      covered=abs(z$theta-.5)<=cv*z$se,n_used=z$n,
      auxiliary_share=mean(vapply(folds,function(f) length(f$aux),numeric(1)))/nrow(X),
      effective_fit_share=mean(vapply(folds,function(f) mean(lengths(f$groups)),numeric(1)))/nrow(X),
      score_share=z$n/T,bandwidth=z$bandwidth)
    answers[[length(answers)+1L]] <<- row
  }
  for(design in c("rcf","nlo")) {
    folds <- if(design=="rcf") rcf else make_folds(nrow(X),K,"nlo")
    metrics <- if(design=="rcf") c("goldilocks","rmse") else "rmse"
    residual_sets <- setNames(lapply(metrics,function(m) list(y=rep(NA_real_,nrow(X)),d=rep(NA_real_,nrow(X)))),metrics)
    for(k in seq_along(folds)) for(j in 1:2) {
      f <- folds[[k]]; target <- if(j==1) y else d
      pred <- lapply(f$groups,function(g) lasso_predict(X,target,g,f$main,lambda,FALSE))
      avg <- Reduce(`+`,pred)/length(pred)
      for(metric in metrics) residual_sets[[metric]][[j]][f$main] <- target[f$main]-avg[,match(penalties[[metric]][k,j],lambda)]
    }
    for(metric in metrics) append_result(residual_sets[[metric]],folds,paste(design,metric,sep="_"),
      if(design=="rcf") "archive_rcf" else "archive_nlo")
    if(extension) for(metric in metrics) append_result(residual_sets[[metric]],folds,
      paste(design,metric,"common_hac",sep="_"),"paper")
  }
  if(extension) for(design in c("random","blocked","forward")) {
    folds <- make_folds(nrow(X),K,design,seed=dat$seed)
    cal <- calibrate(X,y,d,folds,lambda,metric="goldilocks",intercept=FALSE)
    res <- crossfit_residuals(X,y,d,folds,cal$lambda,FALSE)
    append_result(res,folds,paste0(design,"_goldilocks_common_hac"),"paper")
  }
  do.call(rbind,answers)
}

run_mc_cell <- function(config) {
  source("scripts/load.R"); source("R/monte_carlo.R")
  T <- config$T; K <- config$K; B <- config$B
  filename <- sprintf("results/mc_cells/T%d_K%d_B%d.rds",T,K,B)
  # A checkpoint is reused only if the code and data it was built from are unchanged.
  fingerprint <- unname(tools::md5sum(c("R/dgp.R","R/folds.R","R/nuisance.R","R/score.R",
    "R/monte_carlo.R","data/raw/coefficient_uniforms.csv")))
  force <- tolower(Sys.getenv("DML_FORCE_MC","false"))%in%c("true","1","yes")
  if(!force && file.exists(filename)) {
    cached <- readRDS(filename)
    if(identical(attr(cached,"fingerprint"),fingerprint)) return(cached)
  }
  model <- build_svar(); rows <- vector("list",B); started <- proc.time()[3]
  for(b in seq_len(B)) {
    seed <- as.integer(100000L+T*10000L+b)
    dat <- simulate_svar(T,seed,model)
    z <- simulate_estimators(dat,K,extension=K==6L)
    z$T <- T; z$K <- K; z$rep <- b; z$seed <- seed; rows[[b]] <- z
  }
  result <- do.call(rbind,rows)
  attr(result,"seconds") <- unname(proc.time()[3]-started)
  attr(result,"fingerprint") <- fingerprint
  saveRDS(result,filename); result
}

summarize_mc <- function(raw) {
  pieces <- split(raw,interaction(raw$T,raw$K,raw$method,drop=TRUE))
  do.call(rbind,lapply(pieces,function(z) {
    B <- nrow(z); bias <- mean(z$estimate)-.5
    data.frame(T=z$T[1],K=z$K[1],method=z$method[1],B=B,mean_estimate=mean(z$estimate),
      bias=bias,bias_pct=abs(bias)/.5*100,coverage=mean(z$covered),
      rmse=sqrt(mean((z$estimate-.5)^2)),sd_estimate=sd(z$estimate),mean_se=mean(z$se),
      bias_mcse=sd(z$estimate)/sqrt(B),coverage_mcse=sqrt(mean(z$covered)*(1-mean(z$covered))/B),
      n_used=mean(z$n_used),auxiliary_share=mean(z$auxiliary_share),
      effective_fit_share=mean(z$effective_fit_share),score_share=mean(z$score_share))
  }))
}
