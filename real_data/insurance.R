#install.packages("CASdatasets", repos = "http://dutangc.perso.math.cnrs.fr/RRepository/pub/", type="source")
library(CASdatasets)
source("functions_ci_wilks.R")

data("fremarine")
table(fremarine$ShipCateg)

fre_data<-fremarine[fremarine$ShipCateg=="Troller",]
data<-fre_data$ClaimPaid[fre_data$ClaimPaid>0]
data
n<-length(data);n
K<-1:(n-1)
p<-.05
alpha<-(1-p)^n ; alpha


#second order parameter
rho<-mop(data,1,1,method="RBMOP")$rho;rho

#confidence intervals
nci1<-exp(cik_logweiss(data,K=K,p=p,alpha=2*alpha,int="NCI1")$ubounds)
nci3<-exp(cik_logweiss(data,K=K,p=p,alpha=2*alpha,int="NCI3")$ubounds)
nci5<-exp(cik_logweiss(data,K=K,p=p,alpha=2*alpha,int="NCI5")$ubounds)
rnci<-cik_ref_fre(data,p=p,K=K,alpha=2*alpha)$ubounds
wnci<-cik_wilks_fre(data,p=p,K=K,alpha=2*alpha)$ubounds
wrnci<-cik_wilks_ref_fre(data,p=p,K=K,alpha=2*alpha)$ubounds
krn<-4+which.min(rnci[5:39])
kwrn<-4+which.min((wrnci)[5:39])
krn
kwrn
rnci[krn]
wrnci[kwrn]
ylim<-c(0,200)
xlim<-c(5,40)
wnci-wrnci
nci1-rnci
ggplot()+
  geom_hline(yintercept=max(data),linewidth = 2,colour="grey40")+
  geom_line(aes(x=K,y=nci1,colour="NCI1"),linewidth = 2)+
  geom_line(aes(x=K,y=nci3,colour="NCI3"),linewidth = 2)+
  geom_line(aes(x=K,y=nci5,colour="NCI5"),linewidth = 2)+
  geom_line(aes(x=K,y=wnci,colour="WNCI"),linewidth = 2)+
  geom_line(aes(x=K,y=rnci,colour="RNCI"),linewidth = 2)+
  geom_line(aes(x=K,y=wrnci,colour="WRNCI"),linewidth = 2)+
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
  labs(x="k",y="quantile (thousands of euros)")+
  theme_linedraw()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
  )



#hillplot
ylim_hill<-c(.5,1.6)
xlim_hill<-c(0,40)
br_hill<-seq(0,3,by=.1)
k_h<-27
Hill(data)$gamma[k_h]

ggplot()+
  geom_line(aes(x=K,y=Hill(data)$gamma),linewidth=2)+
  geom_vline(xintercept = k_h,linetype=5,colour="navyblue",linewidth=2)+
  labs(x="k",y="gamma")+
  coord_cartesian(ylim=ylim_hill)+
  scale_y_continuous(breaks=br_hill)+
  scale_x_continuous(limits = xlim_hill)+
  theme_linedraw()+
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
  )

#qqplot
qqp(data,kmax = k_h)