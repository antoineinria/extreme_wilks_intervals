source("functions_ci_wilks.R")
load("params.RData")
n<-59

p<-.05 #comparison with  standard Wilks at n=59
distr<-"burr"
alpha<-.05
K<-5:40 #for k not too small

quantiles<-function(j){
    rho<-rhos_train[j] 
    G<-gammas_train[j]
    seed<-seeds_res[j]
    
    set.seed(seed=seed)
    if(distr=="burr"){
      variables<-rburr(n*M,1/G,rho)
      quant<-(qburr(1-p,1/G,rho))
    }else if(distr=="frechet"){
      variables<-rfrechet(n*M,1/G)
      quant<-(qfrechet(1-p,1/G))
    }else if(distr=="invgamma"){
      variables<-rinvgamma(n*M,-1/rho)
      quant<-(qinvgamma(1-p,-1/rho))
    }else if(distr=="fisher"){
      df1<-1/G #arbitrary value  
      df2<- -2/rho
      variables<-rf(n*M,df1,df2)
      quant<-(qf(1-p,df1,df2))
    }else if(distr=="student"){
      df<- -2/rho
      variables<-abs(rt(n*M,df))
      quant<-(qt(1-p/2,df))
    }else{
      stop("The only distributions allowed are 'burr', 'frechet', 'invgamma', 'fisher' and 'student'.")
    }
    #quant=target quantile
    Data<-matrix(variables,nrow = M, ncol= n)
    #Data= matrix of the data
    Errs_ci_n1<-matrix(0,nrow=M,ncol=length(K))
    Errs_ci_n3<-matrix(0,nrow=M,ncol=length(K))
    Errs_ci_n5<-matrix(0,nrow=M,ncol=length(K))
    Errs_ci_wn<-matrix(0,nrow=M,ncol=length(K))
    Errs_ci_rn<-matrix(0,nrow=M,ncol=length(K))
    Errs_ci_wrn<-matrix(0,nrow=M,ncol=length(K))
    Err_ci_wilks<-numeric(M)
    
    #only upper bounds in this comparison
    Ub_n1<-matrix(0,nrow=M,ncol=length(K))
    Ub_n3<-matrix(0,nrow=M,ncol=length(K))
    Ub_n5<-matrix(0,nrow=M,ncol=length(K))
    Ub_wn<-matrix(0,nrow=M,ncol=length(K))
    Ub_rn<-matrix(0,nrow=M,ncol=length(K))
    Ub_wrn<-matrix(0,nrow=M,ncol=length(K))

    for(i in 1:M){
      ci_n1<-cik_fre(Data[i,],p,K,K2=K,b=0,alpha=2*alpha)
      ubounds_n1<-ci_n1$ubounds
      Ub_n1[i,]<-ubounds_n1
      Errs_ci_n1[i,quant>ubounds_n1]<-1
      
      ci_n3<-cik_logfre(Data[i,],p=p,K=K,alpha=2*alpha,int="NCI3")
      ubounds_n3<-exp(ci_n3$ubounds)
      Ub_n3[i,]<-ubounds_n3
      Errs_ci_n3[i,quant>ubounds_n3]<-1
      
      ci_n5<-cik_logfre(Data[i,],p=p,K=K,alpha=2*alpha,int="NCI5")
      ubounds_n5<-exp(ci_n5$ubounds)
      Ub_n5[i,]<-ubounds_n5
      Errs_ci_n5[i,quant>ubounds_n5]<-1
      
      ci_wn<-cik_wilks_fre(Data[i,],p=p,K=K,alpha=2*alpha)
      ubounds_wn<-ci_wn$ubounds
      Ub_wn[i,]<-ubounds_wn
      Errs_ci_wn[i,(quant)>ubounds_wn]<-1
      
      ci_rn<-cik_ref_fre(Data[i,],p=p,K=K,alpha=2*alpha)
      ubounds_rn<-ci_rn$ubounds
      Ub_rn[i,]<-ubounds_rn
      Errs_ci_rn[i,(quant)>ubounds_rn]<-1
      
      ci_wrn<-cik_wilks_ref_fre(Data[i,],p=p,K=K,alpha=2*alpha)
      ubounds_wrn<-ci_wrn$ubounds
      Ub_wrn[i,]<-ubounds_wrn
      Errs_ci_wrn[i,(quant)>ubounds_wrn]<-1
    }
    Ub_wilks<-apply(Data,1,max)
    
    #error rates
    errs_ci_n1<-colSums(Errs_ci_n1)/M*100
    errs_ci_n3<-colSums(Errs_ci_n3)/M*100
    errs_ci_n5<-colSums(Errs_ci_n5)/M*100
    errs_ci_wn<-colSums(Errs_ci_wn)/M*100
    errs_ci_rn<-colSums(Errs_ci_rn)/M*100
    errs_ci_wrn<-colSums(Errs_ci_wrn)/M*100
    errs_ci_wilks<-sum(Ub_wilks<quant)/M*100

    #standard deviations
    sd_ub_n1<-apply(Ub_n1,2,sd)
    sd_ub_n3<-apply(Ub_n3,2,sd)
    sd_ub_n5<-apply(Ub_n5,2,sd)
    sd_ub_wn<-apply(Ub_wn,2,sd)
    sd_ub_rn<-apply(Ub_rn,2,sd)
    sd_ub_wrn<-apply(Ub_wrn,2,sd)
    sd_ub_wilks<-sd(Ub_wilks)
    
    #mean values of CIs
    mean_ub_n1<-apply(Ub_n1,2,mean)
    mean_ub_n3<-apply(Ub_n3,2,mean)
    mean_ub_n5<-apply(Ub_n5,2,mean)
    mean_ub_wn<-apply(Ub_wn,2,mean)
    mean_ub_rn<-apply(Ub_rn,2,mean)
    mean_ub_wrn<-apply(Ub_wrn,2,mean)
    mean_ub_wilks<-mean(Ub_wilks)
    
    imin_rn<-apply(Ub_rn,1,which.min) #index of minimal value of upper bound for each replication
    umin_rn<-apply(Ub_rn,1,min) #kRNCI
    mean_ub_krn<-mean(umin_rn)
    sd_ub_krn<-sd(umin_rn)
    
    imin_wrn<-apply(Ub_wrn,1,which.min)
    umin_wrn<-apply(Ub_wrn,1,min) #kWRNCI
    mean_ub_kwrn<-mean(umin_wrn)
    sd_ub_kwrn<-sd(umin_wrn)
    
    errs_ci_krn<-sum(umin_rn<quant)/M*100
    errs_ci_kwrn<-sum(umin_wrn<quant)/M*100
    
    return(list(
      "quant"=quant,
      "errs_n1"=errs_ci_n1,
      "errs_n3"=errs_ci_n3,
      "errs_n5"=errs_ci_n5,
      "errs_wn"=errs_ci_wn,
      "errs_rn"=errs_ci_rn,
      "errs_wrn"=errs_ci_wrn,
      "errs_wilks"=errs_ci_wilks,
      "errs_krn"=errs_ci_krn,
      "errs_kwrn"=errs_ci_kwrn,
      "sd_n1"=sd_ub_n1,
      "sd_n3"=sd_ub_n3,
      "sd_n5"=sd_ub_n5,
      "sd_wn"=sd_ub_wn,
      "sd_rn"=sd_ub_rn,
      "sd_wrn"=sd_ub_wrn,
      "sd_wilks"=sd_ub_wilks,
      "sd_krn"=sd_ub_krn,
      "sd_kwrn"=sd_ub_kwrn,
      "mean_n1"=mean_ub_n1,
      "mean_n3"=mean_ub_n3,
      "mean_n5"=mean_ub_n5,
      "mean_wn"=mean_ub_wn,
      "mean_rn"=mean_ub_rn,
      "mean_wrn"=mean_ub_wrn,
      "mean_wilks"=mean_ub_wilks,
      "mean_krn"=mean_ub_krn,
      "mean_kwrn"=mean_ub_kwrn,
      
      "imin_rn"=imin_rn,
      "imin_wrn"=imin_wrn
    ))
    
  }
  

quantiles(1)$errs_wrn
#N: number of distrbutions to consider

#matrices of errors, sd and means:
#rows: distributions, columns: values of k
errs_n1<-matrix(0,nrow = N,ncol=length(K))
errs_n3<-matrix(0,nrow = N,ncol=length(K))
errs_n5<-matrix(0,nrow = N,ncol=length(K))
errs_wn<-matrix(0,nrow = N,ncol=length(K))
errs_rn<-matrix(0,nrow = N,ncol=length(K))
errs_wrn<-matrix(0,nrow = N,ncol=length(K))
errs_wilks<-numeric(N)
errs_krn<-numeric(N)
errs_kwrn<-numeric(N)

sd_n1<-matrix(0,nrow = N,ncol=length(K))
sd_n3<-matrix(0,nrow = N,ncol=length(K))
sd_n5<-matrix(0,nrow = N,ncol=length(K))
sd_wn<-matrix(0,nrow = N,ncol=length(K))
sd_rn<-matrix(0,nrow = N,ncol=length(K))
sd_wrn<-matrix(0,nrow = N,ncol=length(K))
sd_wilks<-numeric(N)
sd_krn<-numeric(N)
sd_kwrn<-numeric(N)

mean_n1<-matrix(0,nrow = N,ncol=length(K))
mean_n3<-matrix(0,nrow = N,ncol=length(K))
mean_n5<-matrix(0,nrow = N,ncol=length(K))
mean_wn<-matrix(0,nrow = N,ncol=length(K))
mean_rn<-matrix(0,nrow = N,ncol=length(K))
mean_wrn<-matrix(0,nrow = N,ncol=length(K))
mean_wilks<-numeric(N)
mean_krn<-numeric(N)
mean_kwrn<-numeric(N)

imin_krn<-matrix(0,nrow=N,ncol=M)
imin_kwrn<-matrix(0,nrow=N,ncol=M)

i<-1
while(i<=N){
  res<-quantiles(i)
  errs_n1[i,]<-res$errs_n1
  errs_n3[i,]<-res$errs_n3
  errs_n5[i,]<-res$errs_n5
  errs_wn[i,]<-res$errs_wn
  errs_rn[i,]<-res$errs_rn
  errs_wrn[i,]<-res$errs_wrn
  errs_wilks[i]<-res$errs_wilks
  errs_krn[i]<-res$errs_krn
  errs_kwrn[i]<-res$errs_kwrn
  
  sd_n1[i,]<-res$sd_n1
  sd_n3[i,]<-res$sd_n3
  sd_n5[i,]<-res$sd_n5
  sd_wn[i,]<-res$sd_wn
  sd_rn[i,]<-res$sd_rn
  sd_wrn[i,]<-res$sd_wrn
  sd_wilks[i]<-res$sd_wilks
  sd_krn[i]<-res$sd_krn
  sd_kwrn[i]<-res$sd_kwrn
  
  mean_n1[i,]<-res$mean_n1
  mean_n3[i,]<-res$mean_n3
  mean_n5[i,]<-res$mean_n5
  mean_wn[i,]<-res$mean_wn
  mean_rn[i,]<-res$mean_rn
  mean_wrn[i,]<-res$mean_wrn
  mean_wilks[i]<-res$mean_wilks
  mean_krn[i]<-res$mean_krn
  mean_kwrn[i]<-res$mean_kwrn
  
  imin_krn[i,]<-res$imin_rn
  imin_kwrn[i,]<-res$imin_wrn
  
  print(i)
  i<-i+1 
}



save(
  errs_n1,errs_n3,errs_n5,errs_wn,errs_rn,errs_wrn,errs_wilks,errs_krn,errs_kwrn,
  sd_n1,sd_n3,sd_n5,sd_wn,sd_rn,sd_wrn,sd_wilks,sd_krn,sd_kwrn,
  mean_n1,mean_n3,mean_n5,mean_wn,mean_rn,mean_wrn,mean_wilks,mean_krn,mean_kwrn,
  imin_krn,imin_kwrn,
  file = "n_59/data/errs_burr59.RData"
)
