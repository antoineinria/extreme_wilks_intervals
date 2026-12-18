source("functions_ci_wilks.R")
load("params_wt.RData")
nb<-length(mus)
distr<-"gamma"


quantiles_wt<-function(j){
  mu<-mus[j] #useless for gamma distribution
  scale<-scales[j]
  shape<-shapes[j]
  seed<-seeds[j]
  theta<-1/2
  set.seed(seed-1)
  ci_wt<-algopercentile_ci_gum(n,p=p,M=M,distr=distr,mu=mu,scale=scale,shape=shape,theta=theta,
                               alpha=alpha,interval = cik_wt,seed=seed)
  
  ci_wilks_wt<-algopercentile_ci_gum(n,p=p,M=M,distr=distr,mu=mu,scale=scale,shape=shape,theta=theta,
                                     alpha=alpha,interval = cik_wilks_wt,seed=seed)
  
  ci_ref_wt<-algopercentile_ci_gum(n,p=p,M=M,distr=distr,mu=mu,scale=scale,shape=shape,theta=theta,
                                   alpha=alpha,interval = cik_ref_wt,seed=seed)
  
  ci_wilks_ref_wt<-algopercentile_ci_gum(n,p=p,M=M,distr=distr,mu=mu,scale=scale,shape=shape,theta=theta,
                                         alpha=alpha,interval = cik_wilks_ref_wt,seed=seed)
  
  #algorithm for kRNCI and kWRNCI
  K<-30:(floor(3*n/10))
  
  set.seed(seed=seed)
  if(distr=="weibull"){
    variables<-rweibull(n*M,shape=1/theta,scale = scale)
    quant<-qweibull(1-p,shape=1/theta,scale = scale)
  }else if(distr=="normal"){
    variables<-abs(rnorm(n*M,mu,sd = scale))
    #true quantile if mu=0
    quant<-qnorm(1-p/2,mean=0,sd=scale)
  }else if(distr=="expo"){
    #depending on the rate parameter
    variables<-rexp(n*M,rate = rate)
    quant<-qexp(1-p,rate=rate)
  }else if(distr=="gamma"){
    #depending on shape and rate parameters
    variables<-rgamma(n*M,shape=shape,rate=rate)
    quant<-qgamma(1-p,shape=shape,rate=rate)
  }else if(distr=="logistic"){
    variables<-abs(rlogis(n*M,location=mu,scale=scale))
    quant<-qtlogis(1-p,location=0,scale=scale,left=0)
  }else{
    stop("The only distributions allowed are 'weibull', 'normal', 'expo', 'gamma' and 'logistic'.")
  }
  
  Data<-matrix(variables,nrow = M, ncol= n)
  #Data= matrix of the data

  kmins_ref<-numeric(M)
  lbounds_k_ref<-numeric(M)
  ubounds_k_ref<-numeric(M)
  
  kmins_wilks_ref<-numeric(M)
  lbounds_k_wilks_ref<-numeric(M)
  ubounds_k_wilks_ref<-numeric(M)
  #matrixes of errors: 
  for(i in 1:M){
    ci_rnci<-cik_ref_wt(data=Data[i,],K=K,p=p,alpha=alpha)
    lbounds_ref<-ci_rnci$lbounds
    ubounds_ref<-ci_rnci$ubounds

    ci_wrnci<-cik_wilks_ref_wt(data=Data[i,],K=K,p=p,alpha=alpha)
    lbounds_wilks_ref<-ci_wrnci$lbounds
    ubounds_wilks_ref<-ci_wrnci$ubounds

    #kmin which minimises the length of the interval
    imin_ref<-which.min(ubounds_ref-lbounds_ref)
    kmins_ref[i]<-K[imin_ref]
    lbounds_k_ref[i]<-lbounds_ref[imin_ref]
    ubounds_k_ref[i]<-ubounds_ref[imin_ref]
    
    imin_wilks_ref<-which.min(ubounds_wilks_ref-lbounds_wilks_ref)
    kmins_wilks_ref[i]<-K[imin_wilks_ref]
    lbounds_k_wilks_ref[i]<-lbounds_wilks_ref[imin_wilks_ref]
    ubounds_k_wilks_ref[i]<-ubounds_wilks_ref[imin_wilks_ref]
  }

  pci_k_ref_wt<-sum(quant<lbounds_k_ref|quant>ubounds_k_ref)/M*100
  pci_k_wilks_ref_wt<-sum(quant<lbounds_k_wilks_ref|quant>ubounds_k_wilks_ref)/M*100
  
  return(list(
    "j"=j,
    "mu"=mu,
    "scale"=scale,
    "theta"=theta,
    "quant"=ci_wt$true_quantile,
    "pci_wt"=ci_wt$percentile,
    "pci_wilks_wt"=ci_wilks_wt$percentile,
    "pci_ref_wt"=ci_ref_wt$percentile,
    "pci_wilks_ref_wt"=ci_wilks_ref_wt$percentile,
    "pci_k_ref_wt"=unname(pci_k_ref_wt),
    "pci_k_wilks_ref_wt"=unname(pci_k_wilks_ref_wt),
    "k_ref"=kmins_ref,
    "k_wref"=kmins_wilks_ref
  ))
}
pci_wts_mu<-numeric(N) #criteria values for NCI
pci_wilks_wts_mu<-numeric(N) #WNCI
pci_ref_wts_mu<-numeric(N) #RNCI
pci_wilks_ref_wts_mu<-numeric(N) #WRNCI
pci_k_ref_wts<-numeric(N) #kRNCI
pci_k_wilks_ref_wts<-numeric(N) #kWRNCI
k_refs<-matrix(0,nrow=N,ncol=M) #k for kRNCI
k_wrefs<-matrix(0,nrow=N,ncol=M) #k for kWRNCI

for(j in 1:N){
  item<-quantiles_wt(j)
  pci_wts[j]<-item$pci_wt
  pci_wilks_wts[j]<-item$pci_wilks_wt
  pci_ref_wts[j]<-item$pci_ref_wt
  pci_wilks_ref_wts[j]<-item$pci_wilks_ref_wt
  pci_k_ref_wts[j]<-item$pci_k_ref_wt
  pci_k_wilks_ref_wts[j]<-item$pci_k_wilks_ref_wt
  k_refs[j,]<-item$k_ref
  k_wrefs[j,]<-item$k_wref
  
}

save(pci_wts,pci_wilks_wts,pci_ref_wts,pci_wilks_ref_wts,
     pci_wts_sc,pci_wilks_wts_sc,pci_ref_wts_sc,pci_wilks_ref_wts_sc,
     file="extreme_wt/percentiles_gamma.RData"
)

