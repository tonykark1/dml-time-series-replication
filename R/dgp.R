# Deterministic PCG64 uniform fixture preserves the authors' coefficient matrices.
# No Python is called by any R script. All SVAR construction and simulation is R.
build_svar <- function(p=100L,specification=c("misspecified","specified")) {
  specification <- match.arg(specification); stopifnot(p==100L)
  n <- p%/%2L+1L
  draws <- read.csv("data/raw/coefficient_uniforms.csv")
  uphi <- draws$value[draws$stream=="phi"]; uP <- draws$value[draws$stream=="P"]
  Phi <- matrix(0,n,n); z <- 0L
  for(j in seq_len(n)) for(i in max(1,j-6L):min(n,j+6L)) {
    delta <- i-j
    value <- if(delta>0) .12/(1+abs(delta)) else if(delta<0) .6*.12/(1+abs(delta)^1.8) else .12
    z <- z+1L; value <- value*(.8+.4*uphi[z])
    if(abs(value)>=1e-4) Phi[i,j] <- value
  }
  radius <- max(Mod(eigen(Phi,only.values=TRUE)$values)); Phi <- Phi*min(1,.95/radius)
  P <- diag(n); z <- n
  for(i in 2:n) for(j in seq_len(i-1L)) {
    z <- z+1L; P[i,j] <- .7/(1+(i-j)^2)*(1.2*uP[z]+.4)
  }
  # Exact index remapping in archive data_generator(n=100): (99,50)->(50,1) zero-based.
  treatment <- if(specification=="misspecified") 2L else 50L
  P[51L,treatment] <- .5
  # Population conditional coefficient, controlling all other contemporaneous series.
  Omega <- solve(tcrossprod(P))
  projection_target <- -Omega[51,treatment]/Omega[51,51]
  list(Phi=Phi,P=P,treatment=treatment,outcome=51L,p=p,n=n,
       structural_target=.5,projection_target=projection_target,specification=specification)
}

simulate_svar <- function(T=100L,seed=123L,model=build_svar(),burn=300L) {
  set.seed(seed)
  n <- model$n; total <- T+1L+burn
  # iid Gaussian innovations; independent R stream, not NumPy bitwise equality.
  innovations <- matrix(rnorm(total*n),total,n,byrow=TRUE)%*%t(model$P)
  Y <- matrix(0,total,n)
  for(t in 2:total) Y[t,] <- drop(model$Phi%*%Y[t-1L,])+innovations[t,]
  Y <- tail(Y,T+1L)
  Z <- cbind(Y[-1,,drop=FALSE],Y[-nrow(Y),,drop=FALSE])
  colnames(Z) <- c(paste0("current_",seq_len(n)),paste0("lag1_",seq_len(n)))
  list(X=Z[,-c(model$outcome,model$treatment),drop=FALSE],
       y=Z[,model$outcome],d=Z[,model$treatment],model=model,seed=seed)
}
