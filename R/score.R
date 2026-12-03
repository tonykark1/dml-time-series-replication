plr_score <- function(y,d,ell,m,theta) (d-m)*(y-ell-theta*(d-m))

hac_lrv <- function(score,bandwidth=1L,df_adjust=0L,center=TRUE) {
  n <- length(score); stopifnot(n>df_adjust,all(is.finite(score)))
  bandwidth <- min(as.integer(bandwidth),n-1L)
  z <- if (center) score-mean(score) else score
  ans <- sum(z*z)/(n-df_adjust)
  if (bandwidth>0L) for (h in seq_len(bandwidth)) {
    ans <- ans+2*(1-h/(bandwidth+1))*sum(z[(h+1L):n]*z[seq_len(n-h)])/(n-df_adjust)
  }
  max(ans,0)
}

stage_two <- function(residuals,folds,intercept=TRUE,horizon=0L,
                      inference=c("archive_rcf","paper","archive_nlo"),bandwidth=NULL) {
  inference <- match.arg(inference)
  K <- length(folds); slopes <- constants <- numeric(K)
  ry <- residuals$y; rd <- residuals$d
  for (k in seq_along(folds)) {
    ix <- folds[[k]]$main; v <- rd[ix]; u <- ry[ix]
    vc <- if(intercept) v-mean(v) else v; uc <- if(intercept) u-mean(u) else u
    if (sum(vc^2)<1e-14) stop("Unidentified fold: no residual treatment variation")
    slopes[k] <- sum(vc*uc)/sum(vc^2)
    constants[k] <- if(intercept) mean(u)-slopes[k]*mean(v) else 0
  }
  theta <- mean(slopes); ix <- sort(unlist(lapply(folds,`[[`,"main")))
  n <- length(ix)
  if (is.null(bandwidth)) bandwidth <- if (inference=="archive_rcf") floor(n^(1/4)) else min(horizon+1L,24L)
  if (inference=="archive_nlo") {
    # Archive NLO averages independent-fold variances, ignoring cross-fold covariance.
    variances <- vapply(seq_along(folds), function(k) {
      ii <- folds[[k]]$main; v <- rd[ii]; vc <- if(intercept) v-mean(v) else v
      e <- ry[ii]-constants[k]-slopes[k]*v; z <- vc*e
      hac_lrv(z,min(horizon+1L,24L),center=FALSE)*length(ii)/sum(vc^2)^2
    },numeric(1))
    se <- sqrt(sum(variances))/K
  } else {
    scores <- rep(NA_real_,length(rd))
    for(k in seq_along(folds)) {
      ii <- folds[[k]]$main
      scores[ii] <- rd[ii]*(ry[ii]-constants[k]-theta*rd[ii])
    }
    J <- mean(rd[ix]^2)
    se <- sqrt(hac_lrv(scores[ix],bandwidth,df_adjust=K)/(n*J^2))
  }
  critical <- if(n<100L) qt(.975,n-2L) else qnorm(.975)
  list(theta=theta,se=se,lower=theta-critical*se,upper=theta+critical*se,
       n=n,K=K,bandwidth=bandwidth,slopes=slopes,constants=constants)
}

fit_dml <- function(X,y,d,K=6L,design="rcf",metric="goldilocks",lambda=seq(.1,1,length.out=10),
                    nuisance_intercept=FALSE,stage_intercept=TRUE,inference="archive_rcf",
                    seed=42L,odd="archive",purge=0L) {
  folds <- make_folds(nrow(X),K,design,seed,odd,purge)
  audit_folds(folds,nrow(X))
  cal <- calibrate(X,y,d,folds,lambda,metric,intercept=nuisance_intercept)
  res <- crossfit_residuals(X,y,d,folds,cal$lambda,nuisance_intercept)
  list(result=stage_two(res,folds,stage_intercept,inference=inference),
       residuals=res,calibration=cal,folds=folds)
}
