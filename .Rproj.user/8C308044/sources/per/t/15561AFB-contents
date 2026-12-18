source("libraries_wilks.R")

##### Code from A. Franchini et al. (2026) #####
which_vector_min <- function(...) {
  #takes several vectors of same length as arguments
  #and returns a vector indices_min of same length
  #indices_min[i]= the vector name with the minimum
  #value at index i out of the others
  matrice <- do.call(cbind, list(...))
  indices_min <- apply(matrice, 1, which.min)
  return(indices_min)
}

hill_estimator <- function(x, k) {
  x_sorted <- sort(x, decreasing = TRUE)
  log_ratios <- log(x_sorted[1:k]) - log(x_sorted[k + 1])
  return(mean(log_ratios))
}


cik_logfre<-function(data,p,K,alpha=.05,int="NCI5"){
  #data: sample of data (vector) 
  #K: a range of k_n
  #p: probability of the quantile to estimate
  #alpha: error rate for the confidence interval
  #names: can be either NCI1, NCI2, NCI3, NCI4, NCI5, GCI1, GCI2
  #default: NCI5
  n<-length(data)
  hills<-Hill(data)$gamma
  cso<-mop(data,c(1),c(1),"RBMOP")
  b<-cso$beta
  rho<-cso$rho
  weiss<-Weissman.q(data,hills,p)$Q[K]
  hills<-hills[K]
  L<-sqrt(K)/log(K/(n*p))
  lambdas<-sqrt(K)*b*hills*((n/K)**rho)
  if(int=="NCI1"){
    c<-0
    sigmas<-hills
  }else if(int=="NCI2"){
    c<-lambdas/(1-rho)
    sigmas<-hills
  }else if(int=="NCI3"){
    c<-lambdas/(1-rho)
    sigmas<-sqrt(hills**2 + 2*lambdas*hills/(sqrt(K)* (1-rho)**2) + lambdas**2/(K*(1-rho)**2 * (1-2*rho)))
  }else if(int=="NCI4"){
    dns<-K/n/p
    c<-lambdas/(1-rho)+lambdas*(1-dns**rho)/(rho*log(dns))
    sigmas<-sqrt(hills**2*(1+1/log(dns)**2))
  }else if(int=="NCI5"){
    dns<-K/n/p
    c<-lambdas/(1-rho)+lambdas*(1-dns**rho)/(rho*log(dns))
    sigmas<- sqrt(hills**2*(1+1/log(dns)**2) + 2*lambdas*hills/(sqrt(K)* (1-rho)**2) + lambdas**2/(K*(1-rho)**2 * (1-2*rho)))
  } else if(int=="GCI1"){
    c<-0
    g1<-qgamma(alpha/2, shape=K, scale = 1/sqrt(K))
    g2<-qgamma(1-alpha/2, shape=K, scale = 1/sqrt(K))
    l_bounds<-log(weiss)-c/L -hills/L * (g2 - sqrt(K))
    u_bounds<- log(weiss) -c/L-hills/L * (g1- sqrt(K))
    return(list(
      "k"=K,
      "error"=alpha,
      "ci"=int,
      "lbounds"=l_bounds,
      "ubounds"=u_bounds,
      "b"=b,
      "rho"=rho
    ))
  } else if(int=="GCI2"){
    c<-lambdas/(1-rho)
    g1<-qgamma(alpha/2, shape=K, scale = 1/sqrt(K))
    g2<-qgamma(1-alpha/2, shape=K, scale = 1/sqrt(K))
    l_bounds<-log(weiss)-c/L -hills/L * (g2 - sqrt(K))
    u_bounds<- log(weiss) -c/L-hills/L * (g1- sqrt(K))
    return(list(
      "k"=K,
      "error"=alpha,
      "ci"=int,
      "lbounds"=l_bounds,
      "ubounds"=u_bounds,
      "b"=b,
      "rho"=rho
    ))
  }
  q<-qnorm(1-alpha/2)
  l_bounds<-log(weiss)-1/L *(sigmas*q +c)
  u_bounds<- log(weiss)+1/L * (sigmas*q-c)
  return(list(
    "k"=K,
    "error"=alpha,
    "ci"=int,
    "lbounds"=l_bounds,
    "ubounds"=u_bounds,
    "b"=b,
    "rho"=rho
  ))
}


#algorithm to find the quality criterion for a confidence interval
algopercentile_ci_fre<-function(n,gamma,rho,p,
                         M=1000,K=1:(3*n/10),distr="burr",seed=NULL,
                         loginterval=TRUE,alpha=.05,
                         interval=cik_logweiss,...){
  #Algorithm 1 for any kind of confidence interval (that returns the same variables as cik_logweiss)
  #Adapted to Fréchet MDA only
  #n: length of the samples
  #gamma>0,rho<0: parameters of the distribution
  #p: target probability that X>quantile
  #M: number of replications
  #K: vector of k_n
  #distr: either 'burr', 'frechet', 'invgamma', 'fisher' or 'student'
  #seed: a seed for reproducibility for the replications
  #loginterval: for logarithm or real quantile
  #interval: function computing a confidence interval that should have:
  #data as a vector and a vector of k_n for which the ci is computed
  #the interval function must return a list with value:
  #lbounds for the lower bounds of the ci and ubounds for the upper ones
  #... additional arguments for the considered interval function
  set.seed(seed=seed)
  if(distr=="burr"){
    variables<-rburr(n*M,1/gamma,rho)
    quant<-qburr(1-p,1/gamma,rho)
  }else if(distr=="frechet"){
    variables<-rfrechet(n*M,1/gamma)
    quant<-qfrechet(1-p,1/gamma)
  }else if(distr=="invgamma"){
    variables<-rinvgamma(n*M,-1/rho)
    quant<-qinvgamma(1-p,-1/rho)
  }else if(distr=="fisher"){
    df1<-1/gamma #arbitrary value  
    df2<- -2/rho
    variables<-rf(n*M,df1,df2)
    quant<-qf(1-p,df1,df2)
  }else if(distr=="student"){
    df<- -2/rho
    variables<-abs(rt(n*M,df))
    quant<-qt(1-p/2,df)
  }else{
    stop("The only distributions allowed are 'burr', 'frechet', 'invgamma', 'fisher' and 'student'.")
  }
  if(loginterval){
    quant<-log(quant)
  }
  #quant=target quantile
  Data<-matrix(variables,nrow = M, ncol= n)
  #Data= matrix of the data
  Errs_ci<-matrix(0,nrow=M,ncol=length(K))
  #matrixes of errors: 
  #M[i,k]=1 means that for replication i and index k
  #the interval M does not contain the target (log) quantile
  for(i in 1:M){
    ci<-interval(Data[i,],p=p,K=K,alpha=alpha,...)
    lbounds<-ci$lbounds
    ubounds<-ci$ubounds
    Errs_ci[i,quant<lbounds|quant>ubounds]<-1
  }
  errs_ci<-colSums(Errs_ci)/M*100
  #errs_ci = average vector of percentage fo errors 
  #for all replications and each value of k_n between 1 and kmax
  pci<-quantile(errs_ci,.75)
  return(list(
    "Replications"=M,
    "percentile"=unname(pci),
    "true_quantile"=quant
  ))
  #returns the 75% percentiles for the intervals
  #and the true quantile of the Burr distribution
}

algopercentile_ci_gum<-function(n,p,
                                M=1000,K=1:floor(3*n/10),distr="normal",theta=1,mu=0,scale=1,rate=1/scale,shape=1,seed=NULL,
                                alpha=.05, interval=cik_wt,...){
  #Algorithm 1 for any kind of confidence interval (that returns the same variables as cik_logweiss)
  #Adapted to Gumbel MDA only
  #n: length of the samples
  #theta>0: weibull tail parameter
  #mu: loc parameter for normal and logistic
  #rate/scale: parameter for all distributions
  #p: target probability that X>quantile
  #M: number of replications
  #K: vector of k_n
  #distr: either 'weibull', 'normal', 'expo', 'gamma' or 'logistic' or 'gumbel
  #seed: a seed for reproducibility for the replications
  #interval: function computing a confidence interval that should have:
  #data as a vector and a vector of k_n for which the ci is computed
  #the interval function must return a list with value:
  #lbounds for the lower bounds of the ci and ubounds for the upper ones
  #... additional arguments for the considered interval function
  set.seed(seed=seed)
  if(distr=="weibull"){
    variables<-rweibull(n*M,shape=1/theta,scale = scale)
    #true quantile estimator as it is not computable with closed formula
    quant<-qweibull(1-p,shape=1/theta,scale = scale)
  }else if(distr=="normal"){
    variables<-abs(rnorm(n*M,mu,sd = scale))
    set.seed(seed-1)
    quant<-quantile(abs(rnorm(nr,mean = mu,sd=scale)),probs=1-p)
  }else if(distr=="expo"){
    variables<-rexp(n*M,rate = rate)
    quant<-qexp(1-p,rate=rate)
  }else if(distr=="gamma"){
    #depending on shape and rate parameters
    variables<-rgamma(n*M,shape=shape,rate=rate)
    quant<-qgamma(1-p,shape=shape,rate=rate)
  }else if(distr=="logistic"){
    variables<-abs(rlogis(n*M,location=mu,scale=scale))
    #true quantile estimator as it is not computable with closed formula
    set.seed(seed-1)
    quant<-quantile(abs(rlogis(nr,location = mu,scale=scale)),probs=1-p)
  }else if(distr=="gumbel"){
    variables<-abs(rgumbel(n*M,loc=mu,scale=scale))
    #true quantile estimator as it is not computable with closed formula
    quant<-quantile(abs(rgumbel(nr,loc = mu,scale=scale)),probs=1-p)
  }else{
    stop("The only distributions allowed are 'weibull', 'normal', 'expo', 'gamma', 'logistic' and 'gumbel'.")
  }
  Data<-matrix(variables,nrow = M, ncol= n)
  #Data= matrix of the data
  Errs_ci<-matrix(0,nrow=M,ncol=length(K))
  #matrixes of errors: 
  #M[i,k]=1 means that for replication i and index k
  #the interval M does not contain the target (log) quantile
  for(i in 1:M){
    ci<-interval(data=Data[i,],p=p,K=K,alpha=alpha,...)
    lbounds<-ci$lbounds
    ubounds<-ci$ubounds
    Errs_ci[i,quant<lbounds|quant>ubounds]<-1
  }
  errs_ci<-colSums(Errs_ci)/M*100
  #errs_ci = average vector of percentage fo errors 
  #for all replications and each value of k_n between 1 and kmax
  pci<-quantile(errs_ci,.75) #criterion value
  return(list(
    "Replications"=M,
    "percentile"=unname(pci),
    "true_quantile"=quant
  ))
  #returns the 75% percentiles for the intervals
  #and the true quantile of the Burr distribution
}


##### WILKS #####
#weissman estimator
weissmanq<-function(data,gammas,p,K=1:(length(data)-1)){
  #gammas: vector of gamma associated to K
  n<-length(data)
  X<-as.numeric(sort(data))
  d<-K/n/p
  return(
    list(
      "quantile"=X[n-K]*d^(gammas)
    ))
}

#refined weissman estimator
ref_weissmanq<-function(data,p,K=1:(length(data)-1)){
  #does not depend on gammas, only uses the hill estimator here
  n<-length(data)
  X<-as.numeric(sort(data))
  d<-K/n/p
  cso<-mop(X,c(1),c(1),"RBMOP")
  rhohat<-cso$rho
  pow1<--rhohat*log(d)/(1-rhohat)*(1-d^rhohat)
  pow2<-1/rhohat
  Kp<-pmin(K,ceiling(K*pow1^pow2))
  hillsp<-Hill(data)$gamma[Kp]
  return(
    list("quantile"=X[n-K]*d^(hillsp)
    )
  )
}


#NCI
cik_fre<-function(data,p,K=1:(length(data)-1),K2=K,b=0,alpha=.05){
  #data: the min(K) - highest values are positive
  #p: probablity ->0
  #K: k_n, K2: k_n' of same length
  #alpha: confidence level
  n<-length(data)
  delta<-K/(n*p)
  q<-qnorm(1-alpha/2)
  hill<-Hill(data)$gamma[K]
  q_esti<-weissmanq(data=data,gammas=hill,K=K,p=p)$quantile
  l_bounds<-q_esti*exp(-log(delta)/sqrt(K)*hill*q)
  u_bounds<-q_esti*exp(log(delta)/sqrt(K)*hill*q)
  return(list(
    "lbounds"= l_bounds,
    "ubounds"= u_bounds,
    "hill"=hill,
    "q_esti"=q_esti,
    "K"=K,
    "K2"=K2
  ))
}

#WCI 
cik_wilks_fre<-function(data,p,K=1:(length(data)-1),alpha=.05){
  n<-length(data)
  hills<-Hill(data)$gamma
  d<-K/n/p
  q<-qnorm(1-alpha/2)
  hillp1<-hills/(1+q/sqrt(1:(n-1)))
  hillp2<-hills/(1-q/sqrt(1:(n-1)))
  l_bounds<-weissmanq(data,hillp1[K],p,K)$quantile
  u_bounds<-weissmanq(data,hillp2[K],p,K)$quantile
  return(list(
    "lbounds"=l_bounds,
    "ubounds"=u_bounds,
    "hill1"=hillp1,
    "hill2"=hillp2
  ))
}

#RNCI
cik_ref_fre<-function(data,p,K=1:(length(data)-1),alpha=.05){
  #K: a range of k_n
  n<-length(data)
  hills<-Hill(data)$gamma
  d<-K/n/p
  q<-qnorm(1-alpha/2)
  X<-as.numeric(sort(data))
    cso<-mop(X,c(1),c(1),"RBMOP")
    rhohat<-cso$rho
    pow1<--rhohat*log(d)/(1-rhohat)*(1-d^rhohat)
    pow2<-1/rhohat
    Kp<-pmin(K,ceiling(K*pow1^pow2))
    hillsp<-hills[Kp]
    l_bounds<-X[n-K]*d^(hillsp*(1-q/sqrt(Kp)))
    u_bounds<-X[n-K]*d^(hillsp*(1+q/sqrt(Kp)))
  return(list(
    "Kp"=Kp,
    "lbounds"=l_bounds,
    "ubounds"=u_bounds
  ))
}

#WRNCI
cik_wilks_ref_fre<-function(data,p,K=1:(length(data)-1),alpha=.05){
  n<-length(data)
  hills<-Hill(data)$gamma
  d<-K/n/p
  q<-qnorm(1-alpha/2)
  X<-as.numeric(sort(data))
  cso<-mop(X,c(1),c(1),"RBMOP")
  rhohat<-cso$rho
  pow1<--rhohat*log(d)/(1-rhohat)*(1-d^rhohat)
  pow2<-1/rhohat
  #min(K et ça)
  Kp<-pmin(K,ceiling(K*pow1^pow2))
  hillsp<-hills[Kp]
  l_bounds<-X[n-K]*d^(hillsp/(1+q/sqrt(Kp)))
  u_bounds<-X[n-K]*d^(hillsp/(1-q/sqrt(Kp)))
  return(list(
    "lbounds"=l_bounds,
    "ubounds"=u_bounds
  ))
}

#weibull tail

#estimator of weibull tail theta
Theta<-function(data,K=1:(length(data)-1)){
  n<-length(data)
  hill<-Hill(data)$gamma[K]
  thet<-hill/((n/K)*expint_E1(log(n/K)))
  return(list(
    "K"=K,
    "theta"=thet
  ))
}


#general quantile estimator (similar to weissman)
gen_quant_wt<-function(data,p,K=1:(length(data)-1),
                    K2=K){
  #p supposed to ->0
  #length(K2)=length(K)
  #K: for extrapolation factor
  #K2: for theta
  if(length(K)!=length(K2)){
    stop("the length of K between theta and extrapolation factor should be the same")
  }
  n<-length(data)
  delta<-log(1/p)/log(n/K)
  datasort<-as.numeric(sort(data))
  quant<-datasort[n-K]*delta^(Theta(data,K=K2)$theta)
  return(list(
    "K"=K,
    "K2"=K2,
    "Q"=quant
  ))
}

#refined quantile estimator
ref_quant_wt<-function(data,p,K=1:(length(data)-1),y=-1){
  #K: number of data for extrapo factor
  #y~rho<0 for computation of K2
  #generally y=-1
  n<-length(data)
  delta<-log(1/p)/log(n/K)
  datasort<-as.numeric(sort(data))
  if(y==-1){
    beta<-delta*log(delta)/(delta-1)
  }else{
    beta<-((delta^y-1)/(y*log(delta)))^(1/y)
  }
  Kp<-pmin(ceiling(
    n*(K/n)^beta
  ),K,na.rm=TRUE)
  return(
    gen_quant_wt(data,p,K,Kp)    
  )
}

#NCI
cik_wt<-function(data,p,K=1:(length(data)-1),K2=K,b=0,alpha=.05){
  #returns conf interval on the quantile, not the log
  #data: the min(K) - highest values are positive
  #p: probablity ->0
  #K: k_n, K2: k_n' of same length
  #alpha: confidence level
  n<-length(data)
  delta<-log(1/p)/log(n/K)
  q<-qnorm(1-alpha/2)
  q_esti<-gen_quant_wt(data,p,K,K2)$Q
  theta<-Theta(data,K2)$theta
  l_bounds<-exp(log(q_esti)-(q+b)*theta*log(delta)/sqrt(K2))
  u_bounds<-exp(log(q_esti)+(q-b)*theta*log(delta)/sqrt(K2))
  return(list(
    "lbounds"= l_bounds,
    "ubounds"= u_bounds,
    "theta"=theta,
    "q_esti"=q_esti,
    "K"=K,
    "K2"=K2
  ))
}

#WNCI
cik_wilks_wt<-function(data,p,K=1:(length(data)-1),K2=K,b=0,alpha=.05){
  n<-length(data)
  delta<-log(1/p)/log(n/K)
  q<-qnorm(1-alpha/2)
  theta<-Theta(data,K2)$theta
  p1<-exp(-log(n/K)*exp(
    log(delta)/(1+1/sqrt(K2)*(b+q)) 
  ))
  p2<-exp(-log(n/K)*exp(
    log(delta)/(1+1/sqrt(K2)*(b-q)) 
  ))
  l_bounds<-gen_quant_wt(data,p1,K,K2)$Q
  u_bounds<-gen_quant_wt(data,p2,K,K2)$Q
  return(list(
    "lbounds"=l_bounds,
    "ubounds"=u_bounds,
    "p1"=p1,
    "p2"=p2,
    "K"=K,
    "K2"=K2
  ))
}

#RNCI
cik_ref_wt<-function(data,p,K=1:(length(data)-1),y=-1,b=0,alpha=.05){
  #returns conf interval on the quantile for the refined 
  #data: the min(K) - highest values are positive
  #p: probablity ->0
  #K: k_n, K2: k_n' of same length
  #alpha: confidence level
  K2<-ref_quant_wt(data,p,K,y)$K2
  return(cik_wt(
    data=data,K=K,p=p,K2=K2,b=b,alpha=alpha
  ))
}

#WRNCI
cik_wilks_ref_wt<-function(data,p,K=1:(length(data)-1),y=-1,b=0,alpha=.05){
  K2<-ref_quant_wt(data,p,K,y)$K2
  return(
    cik_wilks_wt(data=data,p=p,K=K,K2=K2,b=b,alpha=alpha)
  )
}



#####other functions

#qqplot for Fréchet or Gumbel
qqp<-function(data,kmax=ceiling(length(data)/2),type="frechet"){
  n<-length(data)
  if(type=="frechet"){
    quant_1<-(log(n/c(1:kmax)))-(log(n/(kmax+1)))
  }
  if(type=="weibulltail"){
    quant_1<-log(log(n/c(1:kmax)))-log(log(n/(kmax+1)))
  }
  quant_data<-log(sort(data)[n-c(1:kmax)+1]/sort(data)[n-kmax])
  dqq<-data.frame(quant_1,quant_data)
  model<-lm(quant_data~quant_1, data=dqq)
  graph<-ggplot(dqq, aes(x = quant_1, y = quant_data)) +
    geom_point(size=5) +  # Points de données
    geom_smooth(linewidth=3,se=FALSE,method = "lm", color = "grey") + 
    theme_linedraw() +
    labs(x="quantile",y="quantile")+
    theme(
      # #legend.position = "none",
      axis.text.x = element_text(size = 30),
      axis.text.y = element_text(size = 30),
      axis.title.x = element_text(size = 30),
      axis.title.y = element_text(size = 30),
    )
  show(graph)
  return(coef(model))
}


