n<-1000 #number of data for each sample
p<-1/2/n #1- target probability
alpha<-.05 #error rate of the CI
N<-10000 #number of considered subparameters
M<-1000 #number of replications for each subparameters
nr<-100/p #number of data to compute the estimated target quantile for absnorm and abslogis

set.seed(15)
mus<-runif(N,min = -.1,max=5) #for normal and logistic distributions
scales<-runif(N,min=.1,max=5) #for expo, gamma (2nd argument), weibull (2nd argument)
shapes<-runif(N,min=.5,max=2) #for gamma (1st argument)
thetas<-runif(N,min=.1,max=3) #weibull tail for weibull distribution
K<-1:floor(3*n/10)

seeds<-10001:(10000+N)
save(n,p,alpha,N,M,nr,mus,scales,shapes,thetas,K,seeds,
     file="params_wt.RData"
     )

