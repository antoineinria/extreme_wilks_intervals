source("functions_ci_wilks.R")
source("real_data/functions_decluster_ci.R")

library(lubridate)
library(texmex)

winds_daily<-read.csv2("real_data/winds_jitter.csv")
#winds from Agen + Uniform(-.5,.5)
winds_daily<-winds_daily[month(winds_daily$DATE)%in%c(1,2,3,4,11,12)& !is.na(winds_daily$FF),]

data_winds<-winds_daily$FFj1
var(data_winds)
#summary(data_winds)
n<-length(data_winds);n

#threshold selection
thresholds<-seq(5,14,by=.1)
nth<-length(thresholds)
ks<-numeric(nth)
nvs<-numeric(nth)



#cis: l= lower bound, u= upper bound
lncis<-numeric(nth);uncis<-numeric(nth)
lwncis<-numeric(nth);uwncis<-numeric(nth)
lrncis<-numeric(nth);urncis<-numeric(nth)
lwrncis<-numeric(nth);uwrncis<-numeric(nth)

alpha<-.3

sig0s<-numeric(nth);qgpd0s<-numeric(nth) #sigma and quantle estimators by POT
siggs<-numeric(nth);qgpdgs<-numeric(nth) #quantile estimation with gamma!=0
lcgpd0s<-numeric(nth);ucgpd0s<-numeric(nth) # POT confidence interval, gamma=0
lcgpdgs<-numeric(nth);ucgpdgs<-numeric(nth) # POT ci with estimation of gamma
gammas<-numeric(nth) #gamma estimates

extr_indices<-numeric(nth) #extremal indices
wt_indices<-numeric(nth) #weibull tail indices
rs<-numeric(nth) #run parameters
library(numDeriv)

#target probability
i<-2
p<-1/(i*n) #i=1: 50 years, i=2: 100 years, i=4: 200 years, i=10: 500 years

for( j in 1:nth){
  threshold<-thresholds[j]
  
  nvs[j]<-sum(data_winds>threshold)
  extr_indices[j]<-extremalIndex(data_winds,threshold=threshold)$EIintervals
  extr_index<-extr_indices[j]
  
  cl<-declust(data_winds,threshold=threshold,
              r=ceiling(1/extr_index)
              )
  rs[j]<-cl$r
  data_max<-cl$clusterMaxima #declusterised data over threshold
  ks[j]<-length(data_max)
  k<-ks[j]
  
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
  
i_t<-which(thresholds==7)
t_min<-7; t_max<-10.4 #threshold range for kRNCI and kWRNCI

i_min<-which(thresholds==t_min)
i_max<-which(thresholds==t_max)

#optimal thresholds
trn<-thresholds[i_min-1+
                  which.min((urncis[i_min:i_max] - lrncis[i_min:i_max]))];trn
twrn<-thresholds[i_min-1+
                  which.min((uwrncis[i_min:i_max] - lwrncis[i_min:i_max]))];twrn




ggplot()+
  geom_line(aes(x=thresholds,y=lncis,colour="NCI1"),linewidth = 2)+
  geom_line(aes(x=thresholds,y=uncis,colour="NCI1"),linewidth = 2)+
  geom_line(aes(x=thresholds,y=lwncis,colour="WNCI"),linewidth = 2)+
  geom_line(aes(x=thresholds,y=uwncis,colour="WNCI"),linewidth = 2)+
  geom_line(aes(x=thresholds,y=lrncis,colour="RNCI"),linewidth = 2)+
  geom_line(aes(x=thresholds,y=urncis,colour="RNCI"),linewidth = 2)+
  geom_line(aes(x=thresholds,y=lwrncis,colour="WRNCI"),linewidth = 2)+
  geom_line(aes(x=thresholds,y=uwrncis,colour="WRNCI"),linewidth = 2)+
  # geom_line(aes(x=thresholds,y=lcgpd0s),colour="orange",linewidth = 2)+
  # geom_line(aes(x=thresholds,y=ucgpd0s),colour="orange",linewidth = 2)+
  # geom_line(aes(x=thresholds,y=lcgpdgs),colour="firebrick",linewidth = 2)+
  # geom_line(aes(x=thresholds,y=ucgpdgs),colour="firebrick",linewidth = 2)+
  geom_vline(xintercept = trn,linewidth=2,colour="darkorchid",linetype = 5)+
  geom_vline(xintercept = twrn,linewidth=2,colour="navyblue",linetype = 5)+
  geom_hline(yintercept = max(data_winds),linewidth = 2)+
  labs(x="threshold",y="quantile")+
  scale_x_continuous(breaks=seq(0,100,by=1))+
  coord_cartesian(ylim=c(14,2*max(data_winds)))+
  scale_color_manual(
    name = "",
    values = c(
      "NCI1" = "yellow2",
      "NCI3" = "orange",
      "NCI5" = "firebrick",
      "WNCI" = "forestgreen",
      "RNCI" = "deeppink",
      "WRNCI" = "cyan",
      "k-RNCI"="darkorchid",
      "k-WRNCI" = "navyblue"
    )
  ) +
  theme_linedraw()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  )

#confidence intervals for quantile of probability 1/(10n)
nci<-cbind(lncis,uncis)
wnci<-cbind(lwncis,uwncis)
rnci<-cbind(lrncis,urncis)
wrnci<-cbind(lwrncis,uwrncis)
krnci<-cbind(lkrnci=lrncis[which(thresholds==trn)],ukrnci=urncis[which(thresholds==trn)])
kwrnci<-cbind(lkwrnci=lwrncis[which(thresholds==twrn)],ukwrnci=uwrncis[which(thresholds==twrn)])
trn<-trn;twrn<-twrn
gpd0<-cbind(lcgpds,ucgpds)
twrn
kwrnci
ks[which(thresholds==twrn)]

#extremal index following threshold
ggplot()+
  geom_line(aes(x=thresholds,y=extr_indices),linewidth=2,colour="red")+
  labs(x="threshold",y="extremal index")+
  scale_x_continuous(breaks=seq(0,100,by=1))+
  scale_y_continuous(breaks=seq(0,1,by=.1))+
  theme_linedraw()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  )


#Illustration for the threshold 7
threshold<-7
dc<-declust(data_winds,threshold=threshold,r=2)
dat<-dc$clusterMaxima;length(dat)

#indices of cluster maxima
is_max<-dc$exceedanceTimes[dc$isClusterMax]; is_max

#cluster maxima visualisation
wind_frame<-data.frame(wind=data_winds,
                       days=1:n,
                       dates=as.Date(winds_daily$DATE,format = "%d/%m/%Y")
)

wind_max<-data.frame(
  wind=dat,
  days=1:length(dat),
  dates=(winds_daily$DATE)[is_max]
)

#show decades in the plot
decades <- (as.numeric(year(wind_frame$dates))%%10==0 & 
              as.numeric(month(wind_frame$dates))== 4&
              as.numeric(day(wind_frame$dates)) == 1) ;decades[1]<-TRUE
ggplot()+
  geom_point(data=wind_frame,aes(x=days,y=wind),alpha=.75,size = 1.5)+
  geom_point(data=wind_max,aes(x=wind_frame$days[is_max],y=wind),alpha=.75,size = 2,colour="green")+
  geom_hline(yintercept = threshold,linewidth = 1,colour="red",alpha=.75)+
  scale_x_continuous(    breaks = seq_along(year(wind_frame$dates))[decades],
                         labels = as.numeric(year(wind_frame$dates))[decades]
  )+  
  labs(x="date", y="Wind speed")+
  theme_minimal()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.minor = element_blank()
  )


#autocorrelation plot
autocorrel<-acf(dat,plot=FALSE)
ciline <- qnorm((1 - 0.95)/2)/sqrt(length(dat))
autoc<-with(autocorrel, data.frame(lag, acf))
ggplot(data=autoc,mapping=aes(x=lag,y=acf))+
  geom_bar(stat="identity",position="identity",colour="black",fill = "gray50")+
  geom_hline(aes(yintercept = 0)) +
  geom_hline(yintercept = -ciline, linetype = 2, color = 'darkblue') +
  geom_hline(yintercept = ciline, linetype = 2, color = 'darkblue')+
  theme_minimal()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
  )


#qqplot for the data using threshold
k<-length(dat);k
extr_index<-extr_indices[which(thresholds==threshold)]
#number of data rescaled by the extremal index
ni<-ceiling(n*extr_index);ni

quant_1<-log(log(ni/c(1:k)))-log(log(ni/(k+1)))
quant_data<-log(sort(dat)[k-c(1:k)+1]/threshold)
dqq<-data.frame(quant_1,quant_data)
model<-lm(quant_data~quant_1, data=dqq)
ggplot(dqq, aes(x = quant_1, y = quant_data)) +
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
ni
k
extr_indices[i_t]
