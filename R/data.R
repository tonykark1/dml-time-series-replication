lag_vector <- function(x,k=1L) if(k==0L) x else c(rep(NA_real_,k),head(x,-k))
lead_vector <- function(x,k=1L) if(k==0L) x else c(tail(x,-k),rep(NA_real_,k))
transform_series <- function(x,code) {
  switch(as.character(code), `1`=x, `2`=x-lag_vector(x),
    `3`=c(NA_real_,NA_real_,diff(x,differences=2)), `4`=log(x),
    `5`=100*(log(x)-lag_vector(log(x))),
    `6`=c(NA_real_,NA_real_,diff(log(x),differences=2)),
    `7`=100*(x/lag_vector(x)-1), `8`=log(x)-lag_vector(log(x),12),
    `81`=log(x)-lag_vector(log(x),4), `10`=x-lag_vector(x,12),
    `101`=x-lag_vector(x,4), `11`=100*(x/lag_vector(x,12)-1),
    `111`=100*(x/lag_vector(x,4)-1), stop("Unsupported transformation code: ",code))
}

empirical_spec <- function() list(
  treatment="Tier 1 capital to risk-weighted assets_Percent",
  outcomes=c("Tier 1 capital","Risk-weighted assets","PNFC_Spread","PNFC_Lending_K2020","GDP_K2020"),
  dropped=c("Tier 1 capital_to_total_Assets_Percent","Specific provisions","NPLs","Total assets",
    "Regulatory capital to risk-weighted assets_Percent","Total regulatory capital"),
  K=6L,lags=3L,H=8L,lambda=seq(1e-6,.1,length.out=100),S=3L)

prepare_empirical <- function(outcome,calendar=c("archive","strict")) {
  calendar <- match.arg(calendar); spec <- empirical_spec()
  raw <- read.csv("data/raw/data_macroprudential.csv",check.names=FALSE,stringsAsFactors=FALSE)
  raw <- raw[,!names(raw)%in%spec$dropped]
  dates <- as.Date(substr(raw[-(1:2),1],1,10)); names0 <- names(raw)[-1]
  speed <- as.character(raw[1,-1]); codes <- as.integer(raw[2,-1])
  levels <- sapply(raw[-(1:2),-1],as.numeric)
  stopifnot(!is.unsorted(dates),!anyDuplicated(dates))
  # A calendar-strict alternative inserts missing quarters before differencing.
  qid <- as.integer(format(dates,"%Y"))*4L+(as.integer(format(dates,"%m"))-1L)%/%3L
  if(calendar=="strict") {
    allq <- seq(min(qid),max(qid)); expanded <- matrix(NA_real_,length(allq),ncol(levels),dimnames=list(NULL,names0))
    expanded[match(qid,allq),] <- levels; levels <- expanded
    all_dates <- rep(as.Date(NA),length(allq)); all_dates[match(qid,allq)] <- dates
    dates <- all_dates; qid <- allq
  }
  transformed <- sapply(seq_along(names0),function(j) transform_series(levels[,j],codes[j]))
  colnames(transformed) <- names0
  if(calendar=="archive") {
    keep <- complete.cases(transformed); transformed <- transformed[keep,,drop=FALSE]
    dates <- dates[keep]; qid <- qid[keep]
  }
  fast <- names0[speed=="fast"]
  stopifnot(!outcome%in%fast,!spec$treatment%in%fast)
  X <- transformed[,fast,drop=FALSE]
  for(k in seq_len(spec$lags)) {
    lagged <- apply(transformed,2,lag_vector,k=k)
    colnames(lagged) <- paste0("lag",k,"_",names0); X <- cbind(X,lagged)
  }
  X <- cbind(cons=1,X)
  leads <- sapply(0:spec$H,function(h) lead_vector(transformed[,outcome],h))
  d <- transformed[,spec$treatment]
  eligible <- seq_len(nrow(X))>spec$lags & seq_len(nrow(X))<=nrow(X)-spec$H
  eligible <- eligible & !is.na(dates) & dates>=as.Date("2005-12-31")
  if(calendar=="strict") eligible <- eligible & complete.cases(X,d,leads)
  ix <- which(eligible); ix <- head(ix,length(ix)-length(ix)%%spec$K)
  stopifnot(length(ix)>0L,all(is.finite(X[ix,,drop=FALSE])),all(is.finite(leads[ix,,drop=FALSE])))
  # Retain source quarter IDs so gaps can never be mistaken for consecutive observations.
  list(X=X[ix,,drop=FALSE],y=leads[ix,1],d=d[ix],leads=leads[ix,,drop=FALSE],
       dates=dates[ix],quarter=qid[ix],code=codes[match(outcome,names0)],calendar=calendar,
       feature_names=colnames(X),metadata=data.frame(variable=names0,speed=speed,code=codes))
}
