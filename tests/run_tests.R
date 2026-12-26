source("scripts/load.R")
test_results <- list()
check <- function(name,expr) {
  t <- system.time(force(expr))[3]
  test_results[[length(test_results)+1L]] <<- data.frame(test=name,status="PASS",seconds=unname(t))
  cat("PASS:",name,"\n")
}
check("RCF even/odd folds, directions and explicit tail truncation", {
  for(K in 4:12) {
    fs <- make_folds(103,K); audit_folds(fs,103)
    stopifnot(identical(sort(unlist(lapply(fs,`[[`,"main"))),seq_len((103%/%K)*K)))
    for(f in fs) {
      for(g in f$groups) stopifnot(all(diff(g)>0)||all(diff(g)<0))
      stopifnot(all(c(f$tune_train,f$tune_val)%in%f$aux))
    }
    if(K%%2) stopifnot(length(fs[[(K+1)%/%2]]$groups)==2)
  }
})
check("Neighbor deletion excludes entire adjacent blocks", {
  fs <- make_folds(120,6,"nlo")
  for(f in fs) stopifnot(all(abs((f$aux-1L)%/%20L+1L-f$k)>1L))
})
check("Forward-only fitting and tuning use strictly earlier observations", {
  fs <- make_folds(120,6,"forward")
  stopifnot(length(fs)==4L)
  for(f in fs) stopifnot(max(c(f$aux,f$tune_val,f$tune_train))<min(f$main),
                         max(f$tune_train)<min(f$tune_val))
})
check("Goldilocks population variance, tie and short-grid behavior", {
  stopifnot(goldilocks_select(rep(1,10))==1L,goldilocks_select(c(2,1),3)==2L)
  e <- c(3,2,1.1,1,1.01,1.02,2,3)
  stopifnot(goldilocks_select(e)==4L)
})
check("Seeded SVAR is identical; changed seeds change innovations", {
  a <- simulate_svar(100,8); b <- simulate_svar(100,8); c <- simulate_svar(100,9)
  stopifnot(identical(a,b),!identical(a$X,c$X),ncol(a$X)==100L,
    max(Mod(eigen(a$model$Phi,only.values=TRUE)$values))<1,
    a$model$P[51,2]==.5,all(a$model$P[upper.tri(a$model$P)]==0))
})
check("Held-out labels cannot affect nuisance selection or prediction", {
  dat <- simulate_svar(60,3); f <- make_folds(60,6)[1]
  a <- calibrate(dat$X,dat$y,dat$d,f,seq(.1,1,length.out=10))
  pred <- lasso_predict(dat$X,dat$y,f[[1]]$aux,f[[1]]$main,a$lambda[1,1])
  dat$y[f[[1]]$main] <- 1000; dat$d[f[[1]]$main] <- -1000
  b <- calibrate(dat$X,dat$y,dat$d,f,seq(.1,1,length.out=10))
  pred2 <- lasso_predict(dat$X,dat$y,f[[1]]$aux,f[[1]]$main,b$lambda[1,1])
  stopifnot(identical(a,b),identical(pred,pred2))
})
check("Odd-fold averaging preserves both targets and the unused tail", {
  set.seed(10); X <- matrix(rnorm(102*3),102,3)
  y <- X[,1]+rnorm(102); d <- X[,2]-X[,1]+rnorm(102)
  fs <- make_folds(102,5); penalties <- cbind(seq(.01,.05,.01),seq(.5,.1,-.1))
  z <- crossfit_residuals(X,y,d,fs,penalties,TRUE)
  f <- fs[[3]]
  for(j in 1:2) {
    target <- list(y,d)[[j]]
    pred <- function(i) lasso_predict(X,target,f$groups[[i]],f$main,penalties[3,j],TRUE)[,1]
    expected <- target[f$main]-(pred(1)+pred(2))/2
    stopifnot(identical(z[[j]][f$main],expected),all(is.na(z[[j]][101:102])))
  }
})
check("PLR score moment and first derivatives vanish at orthogonal oracle", {
  set.seed(45); Q <- qr.Q(qr(cbind(1,matrix(rnorm(400*3),400,3))))
  x <- Q[,2]; v <- Q[,3]; e <- Q[,4]; d <- x+v; y <- .5*d+2*x+e
  ell <- 2.5*x; m <- x; step <- 1e-5
  moment <- function(a,b) mean(plr_score(y,d,ell+a*x,m+b*x,.5))
  stopifnot(abs(moment(0,0))<1e-12,
    abs((moment(step,0)-moment(-step,0))/(2*step))<1e-10,
    abs((moment(0,step)-moment(0,-step))/(2*step))<1e-10,
    abs(sum(v*(y-ell))/sum(v^2)-.5)<1e-12)
})
check("HAC matches explicit Bartlett autocovariances", {
  z <- c(1,-1,2,-2); expected <- sum(z^2)/4+sum(z[2:4]*z[1:3])/4
  stopifnot(abs(hac_lrv(z,1)-expected)<1e-12,hac_lrv(rep(3,10),2)==0)
})
check("Residual OLS and fold aggregation recover known constant slope", {
  d <- seq(-1,1,length.out=120); f <- make_folds(120,6)
  z <- stage_two(list(y=2+3*d,d=d),f,TRUE,inference="paper")
  stopifnot(abs(z$theta-3)<1e-10,z$se<1e-10)
})
check("glmnet penalty objective and no predictor standardization", {
  set.seed(9); X <- matrix(rnorm(200),100,2); y <- 2*X[,1]+rnorm(100,sd=.1)
  pred <- lasso_predict(X,y,1:80,81:100,1e-6,FALSE)
  ols <- X[81:100,]%*%solve(crossprod(X[1:80,]),crossprod(X[1:80,],y[1:80]))
  stopifnot(max(abs(pred-ols))<1e-4)
})
check("Quarterly leads and lags are calendar-valid in strict sample", {
  a <- prepare_empirical("GDP_K2020","strict")
  stopifnot(all(diff(a$quarter)==1L),all(is.finite(a$X)),ncol(a$X)==105L)
})
if(file.exists("results/fit_strict_GDP_K2020.rds")) check("Strict LP has no overlap of main and auxiliary outcome windows", {
  z <- readRDS("results/fit_strict_GDP_K2020.rds"); q <- z$data$quarter
  for(f in z$fit$folds) for(i in c(f$aux,f$tune_train,f$tune_val))
    stopifnot(all(q[i]+8<q[f$main] | q[i]>q[f$main]+8))
})
write.csv(do.call(rbind,test_results),"results/tests.csv",row.names=FALSE)
