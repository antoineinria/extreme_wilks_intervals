#######################
#BURR distributions
source("functions_ci_wilks.R")
load("params.RData")
p59<-.05
#k=1 POUR 5
#k=16 POUR 20
#k=36 POUR 40

#distribution
load("n_59/data/perc_burr59.RData")

quants<-numeric(N)
for( i in 1:N){ #true quantiles of the right distribution
  quants[i]<-qburr(1-p59,alpha = 1/gammas_train[i],rho=rhos_train[i])
}

k<-36


#log RMSE relative to the quantile
rmse_n1<-log(sqrt((mean_n1-quants)[,k]^2+sd_n1[,k]^2)/quants)
rmse_n3<-log(sqrt((mean_n3-quants)[,k]^2+sd_n3[,k]^2)/quants)
rmse_n5<-log(sqrt((mean_n5-quants)[,k]^2+sd_n5[,k]^2)/quants)
rmse_wn<-log(sqrt((mean_wn-quants)[,k]^2+sd_wn[,k]^2)/quants)
rmse_rn<-log(sqrt((mean_rn-quants)[,k]^2+sd_rn[,k]^2)/quants)
rmse_wrn<-log(sqrt((mean_wrn-quants)[,k]^2+sd_wrn[,k]^2)/quants)

#rmse does not depend on k
rmse_krn<-log(sqrt((mean_krn-quants)^2+sd_krn^2)/quants)
rmse_kwrn<-log(sqrt((mean_kwrn-quants)^2+sd_kwrn^2)/quants)
rmse_wilks<-log(sqrt((mean_wilks-quants)^2+sd_wilks^2)/quants)



echg<-seq(0.1,1,by=.1)
echr<-seq(-3,0,by=.5)
echelle<-seq(0,1000,by=10)
sm_vec <- function(x, m=50) { #m=80
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=gammas_train,rho=-rhos_train,
              pn1=rmse_n1,pn3=rmse_n3,pn5=rmse_n5,
              pwn=rmse_wn,prn=rmse_rn,pwrn=rmse_wrn,pwilks=rmse_wilks,
              pkrn=rmse_krn,pkwrn=rmse_kwrn
) #for burr, gamma depend on gammas_train



dib<-as.data.frame(db[rev(order(db[["gamma"]])), ]) #order by gamma
dbs=data.frame(
  x=dib$gamma,
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)


ylim<-c(-3,10)
glim<-c(.1,1)


echelle<-seq(-100,1000,by=1)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=glim, breaks=echg)+
  labs(
    x = "gamma",
    y = "LRMSE"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth =  .3),
    panel.grid.minor = element_line(color = "white",linewidth =  0.3)
  ); graph

rmse_n5-rmse_rn
rmse_n1-rmse_rn
rmse_wn-rmse_wrn

#ERROR RATES

sm_vec <- function(x, m=20) { #m=80
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=gammas_train,rho=rhos_train,
              pn1=errs_n1[,k],pn3=errs_n3[,k],pn5=errs_n5[,k],
              pwn=errs_wn[,k],prn=errs_rn[,k],pwrn=errs_wrn[,k],pwilks=errs_wilks,
              pkrn=errs_krn,pkwrn=errs_kwrn
) #for burr, gamma depend on gammas_train

dib<-as.data.frame(db[rev(order(db[["rho"]])), ])
dbs=data.frame(#x=dib$gamma,
  x=dib$rho, #error rates as functions of RHO
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)

ylim<-c(0,35)
rlim<-c(-3,0)
echr<-seq(-3,0,by=.5)
echelle<-seq(-100,1000,by=2.5)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=rlim, breaks=echr)+
  labs(
    x = "rho",
    y = "NCR"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = .3)
  );graph


#########################
#INVERSE-GAMMA distributions
source("functions_ci_wilks.R")
load("params.RData")
p59<-.05
#k=1 for 5
#k=16 for 20
#k=36 for 40

#distribution
load("n_59/data/perc_invg59.RData")

quants<-numeric(N)
for( i in 1:N){ #true quantiles of the right distribution
  quants[i]<-qinvgamma(1-p59,shape=-1/rhos_train[i])
}

k<-36

#log RMSE relative to the quantile
rmse_n1<-log(sqrt((mean_n1-quants)[,k]^2+sd_n1[,k]^2)/quants)
rmse_n3<-log(sqrt((mean_n3-quants)[,k]^2+sd_n3[,k]^2)/quants)
rmse_n5<-log(sqrt((mean_n5-quants)[,k]^2+sd_n5[,k]^2)/quants)
rmse_wn<-log(sqrt((mean_wn-quants)[,k]^2+sd_wn[,k]^2)/quants)
rmse_rn<-log(sqrt((mean_rn-quants)[,k]^2+sd_rn[,k]^2)/quants)
rmse_wrn<-log(sqrt((mean_wrn-quants)[,k]^2+sd_wrn[,k]^2)/quants)
rmse_krn<-log(sqrt((mean_krn-quants)^2+sd_krn^2)/quants)
rmse_kwrn<-log(sqrt((mean_kwrn-quants)^2+sd_kwrn^2)/quants)
rmse_wilks<-log(sqrt((mean_wilks-quants)^2+sd_wilks^2)/quants)



echg<-seq(0.1,1,by=.1)
echr<-seq(-3,0,by=.5)
echelle<-seq(0,1000,by=10)
sm_vec <- function(x, m=50) { #m=80
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=-rhos_train,rho=-rhos_train,
              pn1=rmse_n1,pn3=rmse_n3,pn5=rmse_n5,
              pwn=rmse_wn,prn=rmse_rn,pwrn=rmse_wrn,pwilks=rmse_wilks,
              pkrn=rmse_krn,pkwrn=rmse_kwrn
) #for burr, gamma depend on gammas_train



dib<-as.data.frame(db[rev(order(db[["gamma"]])), ]) #order by gamma
dbs=data.frame(
  x=dib$gamma,
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)

ylim<-c(-3,10)
glim<-c(.1,1)
echelle<-seq(-100,1000,by=1)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=glim, breaks=echg)+
  labs(
    x = "gamma",
    y = "LRMSE"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  );graph



###############################
#ERROR RATES

sm_vec <- function(x, m=20) { #m=80
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=gammas_train,rho=rhos_train,
              pn1=errs_n1[,k],pn3=errs_n3[,k],pn5=errs_n5[,k],
              pwn=errs_wn[,k],prn=errs_rn[,k],pwrn=errs_wrn[,k],pwilks=errs_wilks,
              pkrn=errs_krn,pkwrn=errs_kwrn
) #for burr, gamma depend on gammas_train

dib<-as.data.frame(db[rev(order(db[["rho"]])), ])
dbs=data.frame(#x=dib$gamma,
  x=dib$rho, #error rates as functions of RHO
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)

ylim<-c(0,35)
rlim<-c(-3,0)
echr<-seq(-3,0,by=.5)
echelle<-seq(-100,1000,by=2.5)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=rlim, breaks=echr)+
  labs(
    x = "rho",
    y = "NCR"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  );graph


###########################
#FISHER distributions
source("functions_ci_wilks.R")
load("params.RData")
p59<-.05
#k=1 for 5
#k=16 for 20
#k=36 for 40

#distribution
load("n_59/data/perc_fish59.RData")

quants<-numeric(N)
for( i in 1:N){ #true quantiles of the right distribution
  quants[i]<-qf(1-p59,df1=1/gammas_train[i],df2=-2/rhos_train[i])
}

k<-36
#log RMSE relative to the quantile
rmse_n1<-log(sqrt((mean_n1-quants)[,k]^2+sd_n1[,k]^2)/quants)
rmse_n3<-log(sqrt((mean_n3-quants)[,k]^2+sd_n3[,k]^2)/quants)
rmse_n5<-log(sqrt((mean_n5-quants)[,k]^2+sd_n5[,k]^2)/quants)
rmse_wn<-log(sqrt((mean_wn-quants)[,k]^2+sd_wn[,k]^2)/quants)
rmse_rn<-log(sqrt((mean_rn-quants)[,k]^2+sd_rn[,k]^2)/quants)
rmse_wrn<-log(sqrt((mean_wrn-quants)[,k]^2+sd_wrn[,k]^2)/quants)
rmse_krn<-log(sqrt((mean_krn-quants)^2+sd_krn^2)/quants)
rmse_kwrn<-log(sqrt((mean_kwrn-quants)^2+sd_kwrn^2)/quants)
rmse_wilks<-log(sqrt((mean_wilks-quants)^2+sd_wilks^2)/quants)



echg<-seq(0.1,1,by=.1)
echr<-seq(-3,0,by=.5)
echelle<-seq(0,1000,by=10)
sm_vec <- function(x, m=50) {
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=-rhos_train,rho=-rhos_train,
              pn1=rmse_n1,pn3=rmse_n3,pn5=rmse_n5,
              pwn=rmse_wn,prn=rmse_rn,pwrn=rmse_wrn,pwilks=rmse_wilks,
              pkrn=rmse_krn,pkwrn=rmse_kwrn
) #for burr, gamma depend on gammas_train
dib<-as.data.frame(db[rev(order(db[["gamma"]])), ]) #order by gamma
dbs=data.frame(#x=dib$gamma,
  x=dib$gamma,
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)

ylim<-c(-3,10)
glim<-c(.1,1)
echelle<-seq(-100,1000,by=1)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=glim, breaks=echg)+
  labs(
    x = "gamma",
    y = "LRMSE"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  );graph


###############################
#ERROR RATES

sm_vec <- function(x, m=20) { #m=80
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=gammas_train,rho=rhos_train,
              pn1=errs_n1[,k],pn3=errs_n3[,k],pn5=errs_n5[,k],
              pwn=errs_wn[,k],prn=errs_rn[,k],pwrn=errs_wrn[,k],pwilks=errs_wilks,
              pkrn=errs_krn,pkwrn=errs_kwrn
) #for burr, gamma depend on gammas_train

dib<-as.data.frame(db[rev(order(db[["rho"]])), ])
dbs=data.frame(#x=dib$gamma,
  x=dib$rho, #error rates as functions of RHO
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)

ylim<-c(0,35)
rlim<-c(-3,0)
echr<-seq(-3,0,by=.5)
echelle<-seq(-100,1000,by=2.5)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=rlim, breaks=echr)+
  labs(
    x = "rho",
    y = "NCR"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  );graph


#############################
#STUDENT distributions
source("functions_ci_wilks.R")
load("params.RData")
p59<-.05
#k=1 for 5
#k=16 for 20
#k=36 for 40

#distribution
load("n_59/data/perc_stud59.RData")

quants<-numeric(N)
for( i in 1:N){ #true quantiles of the right distribution
  quants[i]<-qt(1-p59/2,df=-2/rhos_train[i])
}

k<-36
#log RMSE relative to the quantile
rmse_n1<-log(sqrt((mean_n1-quants)[,k]^2+sd_n1[,k]^2)/quants)
rmse_n3<-log(sqrt((mean_n3-quants)[,k]^2+sd_n3[,k]^2)/quants)
rmse_n5<-log(sqrt((mean_n5-quants)[,k]^2+sd_n5[,k]^2)/quants)
rmse_wn<-log(sqrt((mean_wn-quants)[,k]^2+sd_wn[,k]^2)/quants)
rmse_rn<-log(sqrt((mean_rn-quants)[,k]^2+sd_rn[,k]^2)/quants)
rmse_wrn<-log(sqrt((mean_wrn-quants)[,k]^2+sd_wrn[,k]^2)/quants)
rmse_krn<-log(sqrt((mean_krn-quants)^2+sd_krn^2)/quants)
rmse_kwrn<-log(sqrt((mean_kwrn-quants)^2+sd_kwrn^2)/quants)
rmse_wilks<-log(sqrt((mean_wilks-quants)^2+sd_wilks^2)/quants)



echg<-seq(0.1,1,by=.1)
echr<-seq(-3,0,by=.5)
echelle<-seq(0,1000,by=10)
sm_vec <- function(x, m=50) { #m=80
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=-rhos_train/2,rho=-rhos_train,
              pn1=rmse_n1,pn3=rmse_n3,pn5=rmse_n5,
              pwn=rmse_wn,prn=rmse_rn,pwrn=rmse_wrn,pwilks=rmse_wilks,
              pkrn=rmse_krn,pkwrn=rmse_kwrn
) #for burr, gamma depend on gammas_train

dib<-as.data.frame(db[rev(order(db[["gamma"]])), ]) #order by gamma
dbs=data.frame(#x=dib$gamma,
  x=dib$gamma,
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)

ylim<-c(-3,10)
glim<-c(.1,1)
echelle<-seq(-100,1000,by=1)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=glim, breaks=echg)+
  labs(
    x = "gamma",
    y = "LRMSE"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  );graph


###############################
#ERROR RATES

sm_vec <- function(x, m=20) { #m=80
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(gamma=gammas_train,rho=rhos_train,
              pn1=errs_n1[,k],pn3=errs_n3[,k],pn5=errs_n5[,k],
              pwn=errs_wn[,k],prn=errs_rn[,k],pwrn=errs_wrn[,k],pwilks=errs_wilks,
              pkrn=errs_krn,pkwrn=errs_kwrn
) #for burr, gamma depend on gammas_train

dib<-as.data.frame(db[rev(order(db[["rho"]])), ])
dbs=data.frame(#x=dib$gamma,
  x=dib$rho, #error rates as functions of RHO
  pn1=sm_vec(dib$pn1),
  pn3=sm_vec(dib$pn3),
  pn5=sm_vec(dib$pn5),
  pwn=sm_vec(dib$pwn),
  prn=sm_vec(dib$prn),
  pwrn=sm_vec(dib$pwrn),
  pwilks=sm_vec(dib$pwilks),
  pkrn=sm_vec(dib$pkrn),
  pkwrn=sm_vec(dib$pkwrn)
  
)

ylim<-c(0,35)
rlim<-c(-3,0)
echr<-seq(-3,0,by=.5)
echelle<-seq(-100,1000,by=2.5)
graph<-ggplot(dbs) +
  # geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  # geom_line(aes(x=x,y=pwn, color = "WNCI"),linewidth=2)+
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwilks, color = "WCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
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
      "k-WRNCI" = "navyblue",
      "WCI"="gray40"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=rlim, breaks=echr)+
  labs(
    x = "rho",
    y = "NCR"
  ) +
  theme_linedraw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title.x = element_text(size = 30),
    axis.title.y = element_text(size = 30),
    panel.grid.major = element_line(color = "black",linewidth = .3),
    panel.grid.minor = element_line(color = "white",linewidth = 0.3)
  );graph

