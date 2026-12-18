load( "params.RData")
source("functions_ci_wilks.R")
M<-1000
alpha<-.05
p<-1/(2*n) #target probability close to 0
N<-length(rhos_train)
distr<-"fisher"

#algorithm for NCI1, NCI3 and NCI5 are already in Franchini et al. (2026)
quantiles<-function(j){
  rho<-rhos_train[j] 
  G<-gammas_train[j]
  seed<-seeds_res[j]
  K<-1:floor(3*n/10)
  # n1<-algopercentile_ci_fre(n=n,gamma=G,rho=rho,p=p,M=M,K=K,distr=distr,
  #                           seed=seed, interval = cik_fre,
  #                       alpha=alpha,loginterval=FALSE
  #                       )
  wilks_n1<-algopercentile_ci_fre(n=n,gamma=G,rho=rho,p=p,M=M,K=K,distr=distr,
                                  seed=seed, interval = cik_wilks_fre,
                              alpha=alpha,loginterval=FALSE
                              )
  rw<-algopercentile_ci_fre(n=n,gamma=G,rho=rho,p=p,M=M,K=K,distr=distr,
                        seed=seed, interval = cik_ref_fre,
                        alpha=alpha,loginterval=FALSE)
  wilks_rw<-algopercentile_ci_fre(n=n,gamma=G,rho=rho,p=p,M=M,K=K,distr=distr,
                                  seed=seed, interval = cik_wilks_ref_fre,
                              alpha=alpha,loginterval=FALSE)
  
  #algorithm for kRNCI and kWRNCI
  K<-30:(floor(3*n/10))
  
  df1<-1/G #arbitrary value  
  df2<- -2/rho
  variables<-rf(n*M,df1,df2)
  quant<-qf(1-p,df1,df2)
  
  Data<-matrix(variables,nrow = M, ncol= n)
  #Data= matrix of the data
  
  lb_ref<-numeric(M) #lower and upper bounds of kRNCI
  ub_ref<-numeric(M)
  lb_wilksref<-numeric(M)  #kWRNCI
  ub_wilksref<-numeric(M)
  kmins<-numeric(M); kmins_w<-numeric(M) #optimal k for RNCI and kWRNCI respectively
  
  set.seed(seed)
  i<-1
  while(i<=M){
    ci_rnci<-cik_ref_fre(Data[i,],p=p,K=K,alpha = alpha)
    lr<-ci_rnci$lbounds
    ur<-ci_rnci$ubounds
    imin<-which.min(ur-lr)
    kmins[i]<-K[imin]
    lb_ref[i]<-lr[imin]
    ub_ref[i]<-ur[imin]
    
    ci_wrnci<-cik_wilks_ref_fre(Data[i,],p=p,K=,K,alpha = alpha)
    lrw<-ci_wrnci$lbounds
    urw<-ci_wrnci$ubounds
    imin_w<-which.min(urw-lrw)
    kmins_w[i]<-K[imin_w]
    lb_wilksref[i]<-lrw[imin_w]
    ub_wilksref[i]<-urw[imin_w]
    
    
    i<-i+1
  }
  errs_ref_kmin<-lb_ref>quant|ub_ref<quant 
  err_ref_kmin<-sum(errs_ref_kmin/M*100) #error rate kRNCI
  errs_wilksref_kmin<-lb_wilksref>quant|ub_wilksref<quant
  err_wilksref_kmin<-sum(errs_wilksref_kmin/M*100) #error rate kWRNCI
  
  
  return(list(
    "j"=j,
    "pci_wilks"=wilks_n1$percentile,
    "pci_ref"=rw$percentile,
    "pci_wilks_ref"=wilks_rw$percentile,
    "pci_k_ref"=err_ref_kmin,
    "pci_k_wilks_ref"=err_wilksref_kmin,
    "k_ref"=kmins,
    "k_wref"=kmins_w
  ))
}


quantiles(1)
pci_wilks<-numeric(N) #WNCI
pci_ref<-numeric(N) #RNCI
pci_wilks_ref<-numeric(N) #WRNCI
pci_k_ref<-numeric(N) #kRNCI
pci_k_wilks_ref<-numeric(N) #kWRNCI
k_refs<-matrix(0,nrow = N,ncol=M) #k for kRNCI
k_wrefs<-matrix(0,nrow=N,ncol=M) #k for kWRNCI


#N: number of distributions
for (j in 1:N ) {
  item<-quantiles(j)
  pci_wilks[item$j] <- item$pci_wilks
  pci_ref[item$j] <- item$pci_ref
  pci_wilks_ref[item$j] <- item$pci_wilks_ref
  pci_k_ref[item$j] <- item$pci_k_ref
  pci_k_wilks_ref[item$j] <- item$pci_k_wilks_ref
  k_refs[item$j,]<-item$k_ref
  k_wrefs[item$j,]<-item$k_wref
  
}


load("extreme_frechet/percentiles_fish.RData")

load("extreme_frechet/percentiles_kopt_fish.RData")
pci_wilks<-pswilks_n1_fish; pci_ref<-psrw_fish; pci_wilks_ref<-pswilks_rw_fish
pci_k_ref<-pskrw_fish; pci_k_wilks_ref<-pskwilks_rw_fish
k_refs<-kminsrw; k_wrefs<-kminswilks_rw

save(pci_wilks, pci_ref,pci_wilks_ref,
     pci_k_ref, pci_k_wilks_ref,
     k_refs,k_wrefs,
     file="extreme_frechet/percentiles_fish.RData"
)
