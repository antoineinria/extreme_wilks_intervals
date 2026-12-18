source("functions_ci_wilks.R")
source("real_data/functions_decluster_ci.R")

library(lubridate)
library(texmex)
library(numDeriv)

# winds_daily<-read.csv2("real_data/winds_agen_jitter.csv")
# set.seed(10)
# for (j in 1:100) {
#   winds_daily[[paste0("FFj", j)]] <- winds_daily$FF + runif(
#     nrow(winds_daily), min = -0.5, max = 0.5
#   )
# }
# write.csv2(winds_daily,file = "real_data/winds_jitter.csv",row.names = FALSE)

winds_daily<-read.csv2("real_data/winds_jitter.csv")
n<-length(winds_daily$FF)

#probability level
i<-10
p<-1/(i*n) #i=1: 50 years, i=2: 100 years, i=4: 200 years, i=10: 500 years


nj<-100
thresholds<-seq(5,10.4,by=.1)
nth<-length(thresholds)
alpha<-.3


Lwrncis<-matrix(0,nrow=nj,ncol=nth)
Uwrncis<-matrix(0,nrow=nj,ncol=nth)
lkwrncis<-numeric(nj)
ukwrncis<-numeric(nj)
twrns<-numeric(nj)
Lgpd0s<-matrix(0,nrow=nj,ncol=nth)
Ugpd0s<-matrix(0,nrow=nj,ncol=nth)
Lgpdgs<-matrix(0,nrow=nj,ncol=nth)
Ugpdgs<-matrix(0,nrow=nj,ncol=nth)
Extr_indices<-matrix(0,nrow=nj,ncol=nth)
Gammas<-matrix(0,nrow=nj,ncol=nth)
Qgpd0s<-matrix(0,nrow=nj,ncol=nth)
Qgpdgs<-matrix(0,nrow=nj,ncol=nth)


for(h in 1:nj){
  data_winds<- winds_daily[[paste0("FFj", h)]]

  lncis<-numeric(nth);uncis<-numeric(nth)
  lwncis<-numeric(nth);uwncis<-numeric(nth)
  lrncis<-numeric(nth);urncis<-numeric(nth)
  lwrncis<-numeric(nth);uwrncis<-numeric(nth)
  
  
  sig0s<-numeric(nth);qgpd0s<-numeric(nth) #sigma and quantle estimators by POT
  siggs<-numeric(nth);qgpdgs<-numeric(nth) #quantile estimation with gamma!=0
  lcgpd0s<-numeric(nth);ucgpd0s<-numeric(nth) #bounds of the confidence interval
  lcgpdgs<-numeric(nth);ucgpdgs<-numeric(nth) #ci with estimation of gamma
  gammas<-numeric(nth) #gamma estimates
  
  extr_indices<-numeric(nth) #extremal indices
  wt_indices<-numeric(nth) #weibull tail indices
  rs<-numeric(nth) #run parameters
  
  for( j in 1:nth){
    threshold<-thresholds[j]
    
    extr_indices[j]<-extremalIndex(data_winds,threshold=threshold)$EIintervals
    extr_index<-extr_indices[j]
    
    cl<-declust(data_winds,threshold=threshold,
                r=ceiling(1/extr_index)
    )
    rs[j]<-cl$r
    data_max<-cl$clusterMaxima #declusterised data over threshold
    k<-length(data_max)
    
    hill<-Hill(data_max)$gamma[k-1] 
    wt_indices[j]<-hill/((n/k)*expint_E1(log(n/k)))
    
    
    
    #confidence intervals
    nci<-ci_clust_wt(data_max,data_winds,extr_index=extr_index,p=p,alpha=alpha)
    wnci<-ci_clust_wilks_wt(data_max,data_winds,extr_index=extr_index,p=p,alpha=alpha)
    rnci<-ci_clust_ref_wt(data_max,data_winds,extr_index=extr_index,p=p,alpha=alpha)
    wrnci<-ci_clust_wilks_ref_wt(data_max,data_winds,extr_index=extr_index,p=p,alpha=alpha)
    
    lncis[j]<-nci$lbounds ; uncis[j]<- nci$ubounds
    lwncis[j]<-wnci$lbounds ; uwncis[j]<- wnci$ubounds
    lrncis[j]<-rnci$lbounds ; urncis[j]<- rnci$ubounds
    lwrncis[j]<-wrnci$lbounds ; uwrncis[j]<- wrnci$ubounds 
    
    #gamma estimation
    Z<-(data_max-threshold)
    fit <- optim(c(.1,mean(Z)), llgpd,Z=Z, method = "Nelder-Mead")
    gammas[j]<- fit$par[1]
    
    #Peak over threshold
    
    q<-qnorm(1-alpha/2)
    d<-k/(n*extr_index*p)
    
    sig0s[j]<-mean(Z)
    qgpd0s[j]<-threshold+sig0s[j]*log(d)
    half <- sig0s[j] * log(d) * q / sqrt(k)
    lcgpd0s[j] <- qgpd0s[j] - half
    ucgpd0s[j] <- qgpd0s[j] + half
    
    
    # Z<-(data_max-threshold)
    fit <- optim(fit$par, llgpd,Z=Z, method = "BFGS", hessian = TRUE)
    gammas[j]<-fit$par[1] 
    siggs[j]<-fit$par[2]
    if (abs(gammas[j]) < 1e-8) {qgpdgs[j]<-threshold + siggs[j] * log(d)}
    else{qgpdgs[j]<- threshold + siggs[j] / gammas[j] * (d^(gammas[j]) - 1)}
    qgpdgs[j]<-quant(fit$par)
    V    <- solve(fit$hessian)                 
    g    <- grad(quant, fit$par)
    se   <- sqrt(drop(t(g) %*% V %*% g))
    ci   <- qgpdgs[j] + c(-1, 1) * qnorm(0.975) * se
    lcgpdgs[j]<-ci[1]
    ucgpdgs[j]<-ci[2]
    
    
  }
  #thresholds
  t_min<-7; t_max<-10.4 #threshold range for kWRNCI
  
  i_min<-which(thresholds==t_min)
  i_max<-which(thresholds==t_max)
  
  #optimal thresholds
  twrn<-thresholds[i_min-1+
                     which.min((uwrncis[i_min:i_max] - lwrncis[i_min:i_max]))]
  twrns[h]<-twrn

  
    
  #matrices
  lkwrncis[h]<-lwrncis[which(thresholds==twrn)];ukwrncis[h]<-uwrncis[which(thresholds==twrn)]
  Lwrncis[h,]<-lwrncis ; Uwrncis[h,]<-uwrncis
  Lgpd0s[h,]<-lcgpd0s ; Ugpd0s[h,]<-ucgpd0s
  Lgpdgs[h,]<-lcgpdgs ; Ugpdgs[h,]<-ucgpdgs
  Extr_indices[h,]<-extr_indices
  Gammas[h,]<-gammas
  Qgpd0s[h,]<-qgpd0s; Qgpdgs[h,]<-qgpdgs
  
print(h)  
}
