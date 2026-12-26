local_projection_dml <- function(dat,strict=FALSE) {
  spec <- empirical_spec(); fitting_folds <- make_folds(nrow(dat$X),spec$K)
  if(strict) {
    # Protect the complete outcome windows [quarter(t),quarter(t)+H].
    for(k in seq_along(fitting_folds)) {
      f <- fitting_folds[[k]]; qm <- dat$quarter[f$main]
      safe <- function(g) g[vapply(dat$quarter[g],function(q)
        all(q+spec$H<qm | q>qm+spec$H),logical(1))]
      fitting_folds[[k]]$groups <- lapply(f$groups,safe)
      fitting_folds[[k]]$aux <- sort(unique(unlist(fitting_folds[[k]]$groups)))
      # Tuning must also avoid protected main outcomes; reserve a safe adjacent
      # validation subset and fit preliminary h=0 nuisances on the remainder.
      aux <- fitting_folds[[k]]$aux
      dist <- vapply(dat$quarter[aux],function(q) min(abs(q-qm)),numeric(1))
      val <- aux[order(dist)][seq_len(min(length(f$main),length(aux)%/%2L))]
      fitting_folds[[k]]$tune_val <- val
      fitting_folds[[k]]$tune_train <- setdiff(aux,val)
    }
  }
  # Tune only on the final folds. Treatment and its penalty are fixed across horizons.
  cal <- calibrate(dat$X,dat$y,dat$d,fitting_folds,spec$lambda,S=spec$S,intercept=TRUE)
  treatment <- crossfit_target(dat$X,dat$d,fitting_folds,cal$lambda[,2],TRUE)
  cumulative <- rep(0,nrow(dat$X)); answers <- list(); residuals <- list()
  for(h in 0:spec$H) {
    res <- list(y=crossfit_target(dat$X,dat$leads[,h+1L],fitting_folds,cal$lambda[,1],TRUE),
                d=treatment)
    residuals[[h+1L]] <- res
    cumulative <- cumulative+res$y
    cumulative_res <- list(y=if(dat$code%in%c(2,3,5,7,9)) cumulative else res$y,d=res$d)
    z <- stage_two(cumulative_res,fitting_folds,TRUE,horizon=h,inference="paper")
    answers[[h+1L]] <- data.frame(horizon=h,coefficient=z$theta,se=z$se,
      lower=z$lower,upper=z$upper,n=z$n,K=z$K,bandwidth=z$bandwidth)
  }
  list(irf=do.call(rbind,answers),calibration=cal,folds=fitting_folds,residuals=residuals)
}
