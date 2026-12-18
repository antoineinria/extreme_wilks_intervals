library(evir)
source("functions_ci_wilks.R")
data(danish)
n<-length(danish)
#danish contains dates
data<-danish[1:n]

#plot
plot(data,type="l")

#qqplot with k=1339
qqp(data,kmax=1339)


#autocorrelation plot
autocorrel<-acf(data,plot=FALSE)
ciline <- qnorm((1 - 0.95)/2)/sqrt(length(data))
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



K<-1:(n-1)
#hillplot
ggplot()+
  geom_line(aes(x=K,y=Hill(data)$gamma),linewidth=2)+
  geom_vline(xintercept=1339,colour="navyblue",linetype=5,linewidth=2)+
  labs(x="k",y="gamma")+
  scale_y_continuous(breaks=seq(.2,1,by=.1))+
  theme_linedraw()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
  )

Hill(data)$gamma[1339]
max(data)

#second order parameter
rho<-mop(data,1,1,method="RBMOP")$rho;rho


p<-1/2/n;p
alpha<-.05

#confidence intervals
nci1<-cik_fre(data,p=p,alpha = alpha)
nci3<-cik_logweiss(data,K=K,p=p,alpha=alpha,int="NCI3")
nci5<-cik_logweiss(data,K=K,p=p,alpha=alpha,int="NCI5")
wnci<-cik_wilks_fre(data,p=p,K=K,alpha = alpha)
rnci<-cik_ref_fre(data,p=p,alpha = alpha)
wrnci<-cik_wilks_ref_fre(data,p=p,alpha = alpha)

krn<-499+which.min((rnci$ubounds-rnci$lbounds)[500:1500])
kwrn<-499+which.min((wrnci$ubounds-wrnci$lbounds)[500:1500])
ylim<-c(50,1400)
xlim<-c(200,1500)
ggplot()+
  geom_line(aes(x=K,y=nci1$ubounds,colour="NCI1"),linewidth = 2)+
  geom_line(aes(x=K,y=nci1$lbounds,colour="NCI1"),linewidth = 2)+
  geom_line(aes(x=K,y=exp(nci3$ubounds),colour="NCI3"),linewidth = 2)+
  geom_line(aes(x=K,y=exp(nci3$lbounds),colour="NCI3"),linewidth = 2)+
  geom_line(aes(x=K,y=exp(nci5$ubounds),colour="NCI5"),linewidth = 2)+
  geom_line(aes(x=K,y=exp(nci5$lbounds),colour="NCI5"),linewidth = 2)+
  geom_line(aes(x=K,y=wnci$ubounds,colour="WNCI"),linewidth = 2)+
  geom_line(aes(x=K,y=wnci$lbounds,colour="WNCI"),linewidth = 2)+
  geom_line(aes(x=K,y=rnci$ubounds,colour="RNCI"),linewidth = 2)+
  geom_line(aes(x=K,y=rnci$lbounds,colour="RNCI"),linewidth = 2)+
  geom_line(aes(x=K,y=wrnci$ubounds,colour="WRNCI"),linewidth = 2)+
  geom_line(aes(x=K,y=wrnci$lbounds,colour="WRNCI"),linewidth = 2)+
  geom_vline(xintercept = krn,linetype = 2,colour="darkorchid",linewidth=2)+
  geom_vline(xintercept = kwrn,linetype = 2,colour="navyblue",linewidth=2)+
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
  
  coord_cartesian(ylim = ylim)+
  scale_x_continuous(limits=xlim)+
  labs(x="k",y="quantile (millions of DKK)")+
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

krn
kwrn
#k'(k)
rnci$Kp[krn]

#kRNCI and kWRNCI
c(rnci$lbounds[krn], rnci$ubounds[krn])
c(wrnci$lbounds[kwrn], wrnci$ubounds[kwrn])


