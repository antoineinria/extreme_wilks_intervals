#Burr graph
source("libraries_wilks.R")
load("params.RData")
load("data_adaptiveinterval/percentiles_burr.RData")
load("extreme_frechet/percentiles_burr.RData")

ylim<-c(0,35)
xlim<-c(-3,0)
echx<-seq(-3,0,by=.5)
echelle<-seq(0,100,by=2.5)
#sm_vec: function to smooth a vector 
sm_vec <- function(x, m=10) {
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(x=rhos_train,
              pn1=psn1_burr,pn3=psn3_burr,pn5=psn5_burr,
              pwn=pci_wilks,
              prw=pci_ref,pwrw=pci_wilks_ref,
              pkrw=pci_k_ref,pkwrw=pci_k_wilks_ref
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn1=sm_vec(dib$pn1),
               pn3=sm_vec(dib$pn3),
               pn5=sm_vec(dib$pn5),
               pwn=sm_vec(dib$pwn),
               prw=sm_vec(dib$prw),
               pwrw=sm_vec(dib$pwrw),
               pkrw=sm_vec(dib$pkrw),
               pkwrw=sm_vec(dib$pkwrw)
               
)

graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),,linewidth=2) +
  geom_line(aes(x=x,y=prw,color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrw,color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrw,color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrw,color = "k-WRNCI"),linewidth=2)+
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
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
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




#invgamma graph
source("libraries_wilks.R")
load("params.RData")
load("data_adaptiveinterval/percentiles_invg.RData")
load("extreme_frechet/percentiles_invg.RData")


ylim<-c(0,35)
xlim<-c(-3,0)
echx<-seq(-3,0,by=.5)
echelle<-seq(0,100,by=2.5)
sm_vec <- function(x, m=10) {
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(x=rhos_train,
              pn1=psn1_invg,pn3=psn3_invg,pn5=psn5_invg,
              pwn=pci_wilks,
              prw=pci_ref,pwrw=pci_wilks_ref,
              pkrw=pci_k_ref,pkwrw=pci_k_wilks_ref
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn1=sm_vec(dib$pn1),
               pn3=sm_vec(dib$pn3),
               pn5=sm_vec(dib$pn5),
               pwn=sm_vec(dib$pwn),
               prw=sm_vec(dib$prw),
               pwrw=sm_vec(dib$pwrw),
               pkrw=sm_vec(dib$pkrw),
               pkwrw=sm_vec(dib$pkwrw)
               
)


graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),,linewidth=2) +
  geom_line(aes(x=x,y=prw,color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrw,color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrw,color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrw,color = "k-WRNCI"),linewidth=2)+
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
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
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





#fisher graph
source("libraries_wilks.R")
load("params.RData")
load("data_adaptiveinterval/percentiles_fish.RData")
load("extreme_frechet/percentiles_fish.RData")


ylim<-c(0,35)
xlim<-c(-3,0)
echx<-seq(-3,0,by=.5)
echelle<-seq(0,100,by=2.5)
sm_vec <- function(x, m=30) {
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(x=rhos_train,
              pn1=psn1_fish,pn3=psn3_fish,pn5=psn5_fish,
              pwn=pci_wilks,
              prw=pci_ref,pwrw=pci_wilks_ref,
              pkrw=pci_k_ref,pkwrw=pci_k_wilks_ref
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn1=sm_vec(dib$pn1),
               pn3=sm_vec(dib$pn3),
               pn5=sm_vec(dib$pn5),
               pwn=sm_vec(dib$pwn),
               prw=sm_vec(dib$prw),
               pwrw=sm_vec(dib$pwrw),
               pkrw=sm_vec(dib$pkrw),
               pkwrw=sm_vec(dib$pkwrw)
               
)

graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),,linewidth=2) +
  geom_line(aes(x=x,y=prw,color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrw,color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrw,color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrw,color = "k-WRNCI"),linewidth=2)+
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
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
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







#student graph
source("libraries_wilks.R")
load("params.RData")
load("data_adaptiveinterval/percentiles_stud.RData")
load("extreme_frechet/percentiles_stud.RData")


ylim<-c(0,35)
xlim<-c(-3,0)
echx<-seq(-3,0,by=.5)
echelle<-seq(0,100,by=2.5)
sm_vec <- function(x, m=10) {
  stats::filter(x, rep(1/m, m), sides = 2)
}

db=data.frame(x=rhos_train,
              pn1=psn1_stud,pn3=psn3_stud,pn5=psn5_stud,
              pwn=pci_wilks,
              prw=pci_ref,pwrw=pci_wilks_ref,
              pkrw=pci_k_ref,pkwrw=pci_k_wilks_ref
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn1=sm_vec(dib$pn1),
               pn3=sm_vec(dib$pn3),
               pn5=sm_vec(dib$pn5),
               pwn=sm_vec(dib$pwn),
               prw=sm_vec(dib$prw),
               pwrw=sm_vec(dib$pwrw),
               pkrw=sm_vec(dib$pkrw),
               pkwrw=sm_vec(dib$pkwrw)
               
)

graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn1, color = "NCI1"),linewidth=2) +
  geom_line(aes(x = x, y = pn3, color = "NCI3"),linewidth=2) +
  geom_line(aes(x = x, y = pn5, color = "NCI5"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),,linewidth=2) +
  geom_line(aes(x=x,y=prw,color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrw,color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrw,color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrw,color = "k-WRNCI"),linewidth=2)+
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
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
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








#Gumbel MDA


source("libraries_wilks.R")
load("params_wt.RData")
load("extreme_wt/percentiles_absnorm.RData")
ylim<-c(0,35)
xlim<-c(-.1,5)
echx<-seq(0,5,by=.5)
echelle<-seq(0,100,by=2.5)
sm_vec <- function(x, m=20) {
  stats::filter(x, rep(1/m, m), sides = 2)
}
db=data.frame(x=mus,
              pn=pci_wts_mu,pwn=pci_wilks_wts_mu,
              prn=pci_ref_wts_mu,pwrn=pci_wilks_ref_wts_mu,
              pkrn=pci_k_ref_wts_mu,pkwrn=pci_k_wilks_ref_wts_mu  
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn=sm_vec(dib$pn),
               pwn=sm_vec(dib$pwn),
               prn=sm_vec(dib$prn),
               pwrn=sm_vec(dib$pwrn),
               pkrn=sm_vec(dib$pkrn),
               pkwrn=sm_vec(dib$pkwrn)
)


graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn, color = "NCI"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),linewidth=2) +
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
  scale_color_manual(
    name = "",
    values = c(
      "NCI" = "yellow2",
      "WNCI" = "forestgreen",
      "RNCI" = "deeppink",
      "WRNCI" = "cyan",
      "k-RNCI"="darkorchid",
      "k-WRNCI" = "navyblue"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
  labs(  #CHANGER LE NOM POUR LES AUTRES LOIS
    x = "mu",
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



source("libraries_wilks.R")
load("params_wt.RData")
load("extreme_wt/percentiles_abslogis.RData")
ylim<-c(0,35)
xlim<-c(-.1,5)
echx<-seq(0,5,by=.5)
echelle<-seq(0,100,by=2.5)
sm_vec <- function(x, m=20) {
  stats::filter(x, rep(1/m, m), sides = 2)
}
db=data.frame(x=mus,
              pn=pci_wts_mu,pwn=pci_wilks_wts_mu,
              prn=pci_ref_wts_mu,pwrn=pci_wilks_ref_wts_mu,
              pkrn=pci_k_ref_wts_mu,pkwrn=pci_k_wilks_ref_wts_mu  
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn=sm_vec(dib$pn),
               pwn=sm_vec(dib$pwn),
               prn=sm_vec(dib$prn),
               pwrn=sm_vec(dib$pwrn),
               pkrn=sm_vec(dib$pkrn),
               pkwrn=sm_vec(dib$pkwrn)
)


graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn, color = "NCI"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),linewidth=2) +
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
  scale_color_manual(
    name = "",
    values = c(
      "NCI" = "yellow2",
      "WNCI" = "forestgreen",
      "RNCI" = "deeppink",
      "WRNCI" = "cyan",
      "k-RNCI"="darkorchid",
      "k-WRNCI" = "navyblue"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
  labs(  #CHANGER LE NOM POUR LES AUTRES LOIS
    x = "mu",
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



#GUMBEL
source("libraries_wilks.R")
load("params_wt.RData")
load("extreme_wt/percentiles_gumbel.RData")
ylim<-c(0,35)
xlim<-c(-.1,5)
echx<-seq(0,5,by=.5)
echelle<-seq(0,100,by=2.5)
sm_vec <- function(x, m=20) {
  stats::filter(x, rep(1/m, m), sides = 2)
}
db=data.frame(x=mus,
              pn=pci_wts,pwn=pci_wilks_wts,
              prn=pci_ref_wts,pwrn=pci_wilks_ref_wts,
              pkrn=pci_k_ref_wts,pkwrn=pci_k_wilks_ref_wts  
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn=sm_vec(dib$pn),
               pwn=sm_vec(dib$pwn),
               prn=sm_vec(dib$prn),
               pwrn=sm_vec(dib$pwrn),
               pkrn=sm_vec(dib$pkrn),
               pkwrn=sm_vec(dib$pkwrn)
)

graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn, color = "NCI"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),linewidth=2) +
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
  scale_color_manual(
    name = "",
    values = c(
      "NCI" = "yellow2",
      "WNCI" = "forestgreen",
      "RNCI" = "deeppink",
      "WRNCI" = "cyan",
      "k-RNCI"="darkorchid",
      "k-WRNCI" = "navyblue"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
  labs(  #CHANGER LE NOM POUR LES AUTRES LOIS
    x = "mu",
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




#Gamma
source("libraries_wilks.R")
load("params_wt.RData")
load("extreme_wt/percentiles_gamma.RData")
ylim<-c(0,35)
xlim<-c(.5,2)
echx<-seq(0,5,by=.2)
echelle<-seq(0,100,by=2.5)
sm_vec <- function(x, m=20) {
  stats::filter(x, rep(1/m, m), sides = 2)
}
db=data.frame(x=shapes,
              pn=pci_wts,pwn=pci_wilks_wts,
              prn=pci_ref_wts,pwrn=pci_wilks_ref_wts,
              pkrn=pci_k_ref_wts,pkwrn=pci_k_wilks_ref_wts  
)



dib<-as.data.frame(db[rev(order(db[["x"]])), ])
dbs=data.frame(x=dib$x,
               pn=sm_vec(dib$pn),
               pwn=sm_vec(dib$pwn),
               prn=sm_vec(dib$prn),
               pwrn=sm_vec(dib$pwrn),
               pkrn=sm_vec(dib$pkrn),
               pkwrn=sm_vec(dib$pkwrn)
)


graph<-ggplot(dbs) +
  geom_line(aes(x = x, y = pn, color = "NCI"),linewidth=2) +
  geom_line(aes(x = x, y = pwn, color = "WNCI"),linewidth=2) +
  geom_line(aes(x=x,y=prn, color = "RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pwrn, color = "WRNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkrn, color = "k-RNCI"),linewidth=2)+
  geom_line(aes(x=x,y=pkwrn, color = "k-WRNCI"),linewidth=2)+
  scale_color_manual(
    name = "",
    values = c(
      "NCI" = "yellow2",
      "WNCI" = "forestgreen",
      "RNCI" = "deeppink",
      "WRNCI" = "cyan",
      "k-RNCI"="darkorchid",
      "k-WRNCI" = "navyblue"
    )
  ) +
  scale_y_continuous(limits = ylim, breaks = echelle,
                     sec.axis = sec_axis(~.,breaks=echelle, name = NULL)
  ) +
  scale_x_continuous(limits=xlim, breaks=echx)+
  labs(  #CHANGER LE NOM POUR LES AUTRES LOIS
    x = "a",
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

