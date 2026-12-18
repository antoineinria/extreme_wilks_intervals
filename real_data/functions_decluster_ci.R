source("libraries_wilks.R")


#confidence intervals for declusterised data
#wt for weibull tail context
ci_clust_wt<-function(data_max,data_all,extr_index,p,k2=k,alpha=.05){
  #NCIG
  #data_max: cluster maxima
  #data_all: complete data szet for which the cluster maxima are taken
  #extr_index: value of the extremal index
  #p: 1-target probability ( close to 0)
  #k2: k'(k), default value for NCI
  #alpha: errror rate of the CI
  n<-length(data_all)
  n<-n*extr_index
  k<-length(data_max)
  delta<-log(1/p)/log(n/k)
  q<-qnorm(1-alpha/2)

  hill<-Hill(data_max)$gamma[k2-1] 
  thet<-hill/((n/k2)*expint_E1(log(n/k2)))
  
  q_esti<-min(data_max)*(log(1/p)/log(n/k))^(thet)
  l_bounds<-exp(log(q_esti)-(q)*thet*log(delta)/sqrt(k2))
  u_bounds<-exp(log(q_esti)+(q)*thet*log(delta)/sqrt(k2))
  return(list(
    "lbounds"= l_bounds,
    "ubounds"= u_bounds,
    "theta"=thet,
    "q_esti"=q_esti,
    "k"=k,
    "k2"=k2
  ))
}

ci_clust_ref_wt<-function(data_max,data_all,extr_index,p,alpha=.05){
  #RNCIG
  #data_max: cluster maxima
  #data_all: complete data szet for which the cluster maxima are taken
  #extr_index: value of the extremal index
  #p: 1-target probability ( close to 0)
  #alpha: errror rate of the CI
  n<-ceiling(length(data_all)*extr_index)
  k<-length(data_max)
  delta<-log(1/p)/log(n/k)
  beta<-delta*log(delta)/(delta-1)
  kp<-min(ceiling(
    n*(k/n)^beta
  ),k,na.rm=TRUE)
  return(    
    ci_clust_wt(data_max=data_max,data_all = data_all,extr_index = extr_index,p = p,k2=kp,alpha=alpha)
  )
}

ci_clust_wilks_wt<-function(data_max,data_all,extr_index,p,k2=k,alpha=.05){
  #WNCIG
  #data_max: cluster maxima
  #data_all: complete data szet for which the cluster maxima are taken
  #extr_index: value of the extremal index
  #p: 1-target probability ( close to 0)
  #k2: k'(k), default value for WNCI
  #alpha: errror rate of the CI
  
  n<-ceiling(length(data_all)*extr_index)
  k<-length(data_max)
  delta<-log(1/p)/log(n/k)
  q<-qnorm(1-alpha/2)
  
  hill<-Hill(data_max)$gamma[k2-1] #enlever si pas excès
  thet<-hill/((n/k2)*expint_E1(log(n/k2)))

  p1<-exp(-log(n/k)*exp(
    log(delta)/(1+1/sqrt(k2)*(q)) 
  ))
  p2<-exp(-log(n/k)*exp(
    log(delta)/(1+1/sqrt(k2)*(-q)) 
  ))
  l_bounds<-min(data_max)*(log(1/p1)/log(n/k))^(thet)
  u_bounds<-min(data_max)*(log(1/p2)/log(n/k))^(thet)
  return(list(
    "lbounds"=l_bounds,
    "ubounds"=u_bounds,
    "p1"=p1,
    "p2"=p2,
    "k"=k,
    "k2"=k2
  ))
}

ci_clust_wilks_ref_wt<-function(data_max,data_all,extr_index,p,alpha=.05){
  #WRNCIG  
  #data_max: cluster maxima
  #data_all: complete data szet for which the cluster maxima are taken
  #extr_index: value of the extremal index
  #p: 1-target probability ( close to 0)
  #alpha: errror rate of the CI
  
  n<-ceiling(length(data_all)*extr_index)
  k<-length(data_max)
  delta<-log(1/p)/log(n/k)
  beta<-delta*log(delta)/(delta-1)
  kp<-min(ceiling(
    n*(k/n)^beta
  ),k,na.rm=TRUE)
  return(
    ci_clust_wilks_wt(data_max=data_max,data_all = data_all,extr_index=extr_index,p = p,k2=kp,alpha=alpha)
  )
}


#functions for declusterised Peak over threshold
llgpd <- function(par,Z) {
  #negative log likelihood of a GPD model
  #Z=data_max-threshold
  #x: gamma, s: sigma
  x <- par[1]; s <- par[2]
  z <- 1 + x * Z / s
  if (s <= 0 || any(z <= 0)) return(1e10)
  if (abs(x) < 1e-8) return(k * log(s) + sum(Z) / s)
  k * log(s) + (1 + 1 / x) * sum(log(z))
}
quant <- function(par,Z) {
  #quantile function using POT 
  #Z=data_max-threshold
  #x: gamma, s: sigma
  x <- par[1]; s <- par[2]       
  if (abs(x) < 1e-8) threshold + s * log(d)
  else threshold + s / x * (d^(x) - 1)
}
