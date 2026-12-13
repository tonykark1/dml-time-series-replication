source("scripts/load.R")
spec <- empirical_spec(); blue <- "#176D9C"; orange <- "#C66A27"; green <- "#247D68"
start_png <- function(file,w=1600,h=1050) {
  png(file,width=w,height=h,res=160,type="cairo")
  par(family="sans",col.axis="#394853",col.lab="#243744",col.main="#142F42",las=1)
}
titles <- c("Tier 1 capital","Risk-weighted assets","PNFC lending spread","Real PNFC lending","Real GDP")
for(mode in c("archive","strict")) {
  irfs <- read.csv(paste0("results/empirical_",mode,".csv"))
  start_png(paste0("figures/empirical_",mode,".png"))
  par(mfrow=c(2,3),mar=c(4.1,4.4,3,1),oma=c(1,0,4,0))
  for(i in seq_along(spec$outcomes)) {
    outcome <- spec$outcomes[i]; z <- irfs[irfs$outcome==outcome,]
    pub <- read.csv(file.path("sources/official/replication-package/results/estimation/calibration_goldi",outcome,"results/estimation_results_scaled.csv"))
    yr <- range(z$lower,z$upper,pub$Coefficient,0)
    plot(z$horizon,z$coefficient,type="n",ylim=yr,xlab="Horizon (quarters)",
      ylab=if(i==3) "Basis points" else "Percent",main=titles[i],bty="n")
    abline(h=axTicks(2),col="#E5EBEF",lwd=.7)
    polygon(c(z$horizon,rev(z$horizon)),c(z$lower,rev(z$upper)),col=adjustcolor(blue,.15),border=NA)
    abline(h=0,col="#7D8C96",lty=3)
    lines(z$horizon,z$coefficient,col=blue,lwd=2.2); points(z$horizon,z$coefficient,col=blue,pch=16,cex=.65)
    lines(pub$Horizon,pub$Coefficient,col="#3E4246",lty=2,lwd=1.5)
  }
  plot.new(); legend("center",c("New R / glmnet estimate","New R 95% interval","Official archive estimate"),
    col=c(blue,adjustcolor(blue,.25),"#3E4246"),lty=c(1,NA,2),pch=c(16,15,NA),bty="n",cex=.95)
  mtext(if(mode=="archive") "Italian capital shock: archive-compatible R replication" else
    "Italian capital shock: calendar-aware, purged sensitivity",outer=TRUE,line=1.4,font=2,cex=1.25)
  mtext("Paper normalization: 50 bp increase; K = 6; three lags; Goldilocks S = 3",outer=TRUE,side=1,line=0,cex=.82)
  dev.off()
}
mc <- read.csv("results/simulation_summary.csv"); official <- read.csv("results/official_simulation_targets.csv")
methods <- c("rcf_goldilocks","rcf_rmse","nlo_rmse"); colors <- c(blue,orange,green)
start_png("figures/simulation_comparison.png",1700,1050)
par(mfrow=c(2,4),mar=c(4.1,4,2.6,.8),oma=c(4.5,0,3,0))
for(metric in c("bias_pct","coverage")) for(T0 in c(50,100,200,1000)) {
  z <- mc[mc$T==T0 & mc$method%in%methods,]
  values <- if(metric=="coverage") z[[metric]]*100 else z[[metric]]
  yr <- if(metric=="coverage") c(min(55,values),100) else c(0,max(values)*1.15)
  plot(4:12,rep(NA_real_,9),type="n",ylim=yr,xlab="Folds (K)",ylab=if(metric=="coverage") "95% coverage (%)" else "Absolute bias (%)",
       main=paste("T =",T0),bty="n")
  abline(h=axTicks(2),col="#E5EBEF"); if(metric=="coverage") abline(h=95,lty=3,col="#5D6870")
  for(j in seq_along(methods)) {
    r <- z[z$method==methods[j],]; r <- r[order(r$K),]
    val <- if(metric=="coverage") 100*r[[metric]] else r[[metric]]
    lines(r$K,val,col=colors[j],lwd=1.8,type="b",pch=15+j,cex=.55)
    p <- official[official$T==T0 & official$method==methods[j],]
    if(nrow(p)) lines(p$K,if(metric=="coverage") 100*p$coverage_95 else p$mean_bias_pct,col=adjustcolor(colors[j],.6),lty=2,lwd=1)
  }
}
mtext("Monte Carlo comparison: new R runs (solid) and official targets (dashed)",outer=TRUE,line=1,font=2,cex=1.15)
par(fig=c(0,1,0,1),oma=rep(0,4),mar=rep(0,4),new=TRUE); plot.new()
legend("bottom",c("RCF / Goldilocks","RCF / RMSE","NLO / RMSE"),col=colors,lty=1,lwd=2,bty="n",horiz=TRUE,inset=.01)
dev.off()

ext <- mc[mc$K==6 & grepl("common_hac",mc$method),]
ext_methods <- c("rcf_goldilocks_common_hac","rcf_rmse_common_hac","nlo_rmse_common_hac",
 "random_goldilocks_common_hac","blocked_goldilocks_common_hac","forward_goldilocks_common_hac")
labels <- c("RCF / Goldilocks","RCF / RMSE","NLO / RMSE","Random / Goldilocks","Blocked / Goldilocks","Forward / Goldilocks")
start_png("figures/extension.png",1700,950)
par(mfrow=c(1,3),mar=c(5,10,4,1),oma=c(2,0,2,0))
for(metric in c("bias","coverage","score_share")) {
  z <- ext[ext$T==100,]; z <- z[match(ext_methods,z$method),]
  v <- if(metric=="bias") z$bias else z[[metric]]*100
  error <- if(metric=="bias") z$bias_mcse*1.96 else if(metric=="coverage") z$coverage_mcse*196 else rep(0,length(v))
  xrange <- range(v-error,v+error,if(metric=="coverage") 95 else 0)
  plot(v,6:1,type="n",yaxt="n",ylim=c(.5,6.5),xlim=xrange+diff(xrange)*c(-.07,.07),
    ylab="",xlab=switch(metric,bias="Signed bias (target = 0.5)",coverage="95% coverage (%)",score_share="Score observations / requested T (%)"),
    main=switch(metric,bias="Estimation bias",coverage="Interval coverage",score_share="Sample retention"),bty="n")
  axis(2,at=6:1,labels=labels,las=1,cex.axis=.85)
  abline(v=if(metric=="coverage") 95 else 0,col="#BCC8D0",lty=3)
  segments(v-error,6:1,v+error,6:1,col=blue,lwd=1.5)
  points(v,6:1,pch=16,col=c(blue,rep("#81939D",5)),cex=1.15)
}
mtext("Portfolio extension: identical SVAR draws, T = 100, K = 6",outer=TRUE,line=.5,font=2,cex=1.15)
mtext("Whiskers show Monte Carlo uncertainty. Forward fitting reserves two initial blocks for training and tuning.",side=1,outer=TRUE,line=.5,cex=.85)
dev.off()

start_png("figures/folds.png",1500,620)
par(mfrow=c(1,2),mar=c(4,4,3,1))
for(design in c("rcf","nlo")) {
  f <- make_folds(60,6,design)
  plot(c(0,60),c(.5,6.5),type="n",xlab="Time index",ylab="Fold",yaxt="n",bty="n",main=toupper(design))
  axis(2,at=6:1,labels=1:6,las=1)
  for(k in 1:6) {
    rect(0,7-k-.35,60,7-k+.35,col="#F0F2F4",border=NA)
    for(i in f[[k]]$aux) rect(i-1,7-k-.35,i,7-k+.35,col=adjustcolor(green,.6),border=NA)
    rect(min(f[[k]]$main)-1,7-k-.35,max(f[[k]]$main),7-k+.35,col=blue,border=NA)
  }
}
dev.off()
