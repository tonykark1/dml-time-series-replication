# Equation (3.9)-(3.12). Penalties must be in increasing order.
goldilocks_select <- function(rmse, S=3L) {
  stopifnot(length(rmse)>0L, all(is.finite(rmse)), S>=1L)
  if (length(rmse)<S) return(which.min(rmse))
  starts <- seq_len(length(rmse)-S+1L)
  means <- vapply(starts, function(i) mean(rmse[i:(i+S-1L)]), numeric(1))
  vars <- vapply(starts, function(i) mean((rmse[i:(i+S-1L)]-means[i])^2), numeric(1))
  norm <- function(x) if (diff(range(x))>1e-10) (x-min(x))/diff(range(x)) else rep(0,length(x))
  first <- which.min(norm(vars)+norm(means)); ix <- first:(first+S-1L)
  ix[which.min(rmse[ix])]
}

# sklearn and glmnet Gaussian Lasso both use SSE/(2*n)+lambda*sum(abs(beta)).
# Disable glmnet's default predictor standardization. Center only on training data.
lasso_predict <- function(X, y, train, test, lambda, intercept=FALSE, tol=1e-12) {
  stopifnot(length(train)>=2L, length(test)>0L, all(is.finite(y[train])),
            all(is.finite(X[train,,drop=FALSE])), all(lambda>0))
  model <- glmnet::glmnet(X[train,,drop=FALSE], y[train], alpha=1,
    lambda=sort(unique(lambda), decreasing=TRUE), standardize=FALSE,
    intercept=intercept, control=list(thresh=tol,maxit=1000000L))
  if (model$jerr != 0L) stop("glmnet failed to converge: ", model$jerr)
  as.matrix(predict(model, newx=X[test,,drop=FALSE], s=lambda))
}

calibrate <- function(X,y,d,folds,lambda,metric="goldilocks",S=3L,intercept=FALSE) {
  stopifnot(all(diff(lambda)>0), metric %in% c("goldilocks","rmse"))
  selected <- matrix(NA_real_,length(folds),2,dimnames=list(NULL,c("y","d")))
  profiles <- list()
  for (k in seq_along(folds)) {
    f <- folds[[k]]
    for (j in 1:2) {
      target <- if (j==1) y else d
      pred <- lasso_predict(X,target,f$tune_train,f$tune_val,lambda,intercept)
      errors <- sqrt(colMeans((pred-target[f$tune_val])^2))
      best <- if (metric=="rmse") which.min(errors) else goldilocks_select(errors,S)
      selected[k,j] <- lambda[best]
      profiles[[length(profiles)+1L]] <- data.frame(fold=f$k,nuisance=c("y","d")[j],
        lambda=lambda,rmse=errors,selected=seq_along(lambda)==best)
    }
  }
  list(lambda=selected,profiles=do.call(rbind,profiles))
}

crossfit_target <- function(X,target,folds,penalties,intercept=FALSE) {
  residual <- rep(NA_real_,nrow(X))
  for (k in seq_along(folds)) {
    f <- folds[[k]]
    predictions <- lapply(f$groups,function(g)
      lasso_predict(X,target,g,f$main,penalties[k],intercept)[,1])
    residual[f$main] <- target[f$main]-Reduce(`+`,predictions)/length(predictions)
  }
  residual
}

crossfit_residuals <- function(X,y,d,folds,penalties,intercept=FALSE) {
  list(y=crossfit_target(X,y,folds,penalties[,1],intercept),
       d=crossfit_target(X,d,folds,penalties[,2],intercept))
}
