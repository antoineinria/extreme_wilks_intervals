#following number of blocks m to compute the variance, with n=59
source("libraries_wilks.R")
m_length<-1000
n_length<-1000
G<- .8 #gamma
rho<--1 
ms <- unique(c(3:10,floor(exp(seq(log(10), log(1e6), length.out = 500)))))

m_length<-length(ms)
sds<-numeric(m_length)


i<-1
#n: block sizes
#m: nb of blocks
set.seed(1)
while(i<=m_length){
  n<-59
  m<-ms[i]
  X<-rburr(m*n,1/G,rho)
  X<-matrix(X,nrow=m,ncol=n)
  Ms<-apply(X,1,max)
  sds[i]<-sd(Ms)
  print(i)
  i<-i+1
}

#graph
ggplot()+
  geom_line(aes(x=ms,y=log(sds)),colour="firebrick",linewidth = 2)+
  geom_line(aes(x=ms,y=1/2*(2*G-1)*log(ms)+G*log(n)),linetype=5,linewidth=2)+
  labs(x="number of replications (M)", y="log standard deviation")+
  scale_y_continuous(limits=c(0,15))+
  scale_x_log10()+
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



#following the block sizes n, with M=1000
source("libraries_wilks.R")
n_length<-1100
G<- .8
rho<--1


ns <- unique(floor(exp(seq(log(10), log(1e5), length.out = 500))))
n_length<-length(ns)
sds<-numeric(n_length)


i<-1
#n: block sizes
#m: nb of blocks
while(i<=n_length){
  n<-ns[i]
  m<-1000
  X<-rburr(m*n,1/G,rho)
  X<-matrix(X,nrow=m,ncol=n)
  Ms<-apply(X,1,max)
  sds[i]<-sd(Ms)
  print(i)
  i<-i+1
}

#graph
ggplot()+
  geom_line(aes(x=ns,y=log(sds)),colour="firebrick",linewidth = 2)+
  geom_line(aes(x=ns,y=(G)*log(ns)+1/2*(2*G-1)*log(m)),linetype=5,linewidth=2)+
  labs(x="number of data per block (n)", y="log standard deviation")+
  coord_cartesian(ylim=c(0,15))+
  scale_x_log10()+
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

