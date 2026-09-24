## Bd BRT
## 02 dataviz
## last updated 8/19/2026
## danbeck@ou.edu

## clean environment & plots
rm(list=ls()) 
graphics.off()

## libraries
library(gbm)
library(ggplot2)
library(rsample)
library(InformationValue)
library(sciplot)
library(ggpointdensity)
library(PresenceAbsence)
library(hstats)
library(pdp)
library(patchwork)
library(mgcv)

## set theme
th=theme_bw()+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(axis.title.x=element_text(margin=margin(t=10,r=0,b=0,l=0)))+
  theme(axis.title.y=element_text(margin=margin(t=0,r=10,b=0,l=0)))+
  theme(strip.text=element_text(size=10),
        axis.text=element_text(size=10),
        axis.title=element_text(size=11))

## load in Bd data
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/scripts_repository")
# setwd("/Users/danielbecker/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT")
data=readRDS("cleaned data.RDS")
set=readRDS("model-ready data.RDS")

## load BRTs
# setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT")
brts=readRDS("Bd BRTs.rds")

## repeat for prevalence
wbrts=readRDS("Bd prev BRTs yi.rds")

## report performance

## mean AUC
round(mean(sapply(brts,function(x) x$testAUC),na.rm=T),2)*100
round(sciplot::se(sapply(brts,function(x) x$testAUC),na.rm=T),3)*100
## 81% accuracy

## sensitivity
round(mean(sapply(brts,function(x) x$sen),na.rm=T),2)*100
round(sciplot::se(sapply(brts,function(x) x$sen),na.rm=T),3)*100
## 68% sensitivity

## specificity
round(mean(sapply(brts,function(x) x$spec),na.rm=T),2)*100
round(sciplot::se(sapply(brts,function(x) x$spec),na.rm=T),3)*100
## 78% specificity

## test RMSE
round(mean(sapply(wbrts,function(x) x$testRMSE),na.rm=T),2)*100
round(sciplot::se(sapply(wbrts,function(x) x$testRMSE),na.rm=T),3)*100

## RMSE needs to be back-transformed
round(mean(sapply(wbrts,function(x) metafor::transf.ipft.hm(x$testRMSE,
                                                            targs=list(ni=10^x$testdata$log_N_tested_sum))),na.rm=T),3)*100
round(sciplot::se(sapply(wbrts,function(x) metafor::transf.ipft.hm(x$testRMSE,
                                                                   targs=list(ni=10^x$testdata$log_N_tested_sum))),na.rm=T),4)*100
## test R2
round(mean(sapply(wbrts,function(x) x$testR2),na.rm=T),2)*100
round(sciplot::se(sapply(wbrts,function(x) x$testR2),na.rm=T),3)*100

## pull out relative importance for 0/1
bvinf=lapply(brts,function(x) x$rinf)
bvinf=do.call(rbind,bvinf)

## aggregate mean
bvdata=data.frame(aggregate(rel.inf~var,data=bvinf,mean),
                  aggregate(rel.inf~var,data=bvinf,sciplot::se)["rel.inf"])
names(bvdata)=c("var","rel.inf","rse")
bvdata=bvdata[order(bvdata$rel.inf,decreasing=T),]
rm(bvinf)

## rank
bvdata$rank=1:nrow(bvdata)

## make rmin and rmax (~95% CIs)
bvdata$rmin=bvdata$rel.inf-(1.96*bvdata$rse)
bvdata$rmax=bvdata$rel.inf+(1.96*bvdata$rse)

## sort
bvdata=bvdata[order(bvdata$rel.inf),]
bvdata$var=factor(bvdata$var,levels=bvdata$var)

## repeat for prevalence
pvinf=lapply(wbrts,function(x) x$rinf)
pvinf=do.call(rbind,pvinf)

## aggregate mean
pvdata=data.frame(aggregate(rel.inf~var,data=pvinf,mean),
                  aggregate(rel.inf~var,data=pvinf,sciplot::se)["rel.inf"])
names(pvdata)=c("var","rel.inf","rse")
pvdata=pvdata[order(pvdata$rel.inf,decreasing=T),]
rm(pvinf)

## rank
pvdata$rank=1:nrow(pvdata)

## make rmin and rmax (~95% CIs)
pvdata$rmin=pvdata$rel.inf-(1.96*pvdata$rse)
pvdata$rmax=pvdata$rel.inf+(1.96*pvdata$rse)

## sort
pvdata=pvdata[order(pvdata$rel.inf),]
pvdata$var=factor(pvdata$var,levels=pvdata$var)

## add type
bvdata$type="binary"
pvdata$type="prevalence"

## combine
vdata=rbind.data.frame(bvdata,pvdata)

## classify covariates
vdata$vtype=plyr::revalue(vdata$var,
                          c("FDis"="host diversity",
                            "BodyLength_mm_mean"="morphology",
                            "log_richness"="host diversity",
                            "hfp2022"="global change",
                            "delta_tmax"="global change",
                            "delta_prec"="global change",
                            "elevation"="abiotic",
                            "log_N_tested_sum"="sampling"))

## ifelse
vdata$vtype=as.character(vdata$vtype)
vdata$vtype=ifelse(grepl("prop",vdata$var),
                   "habitat use",vdata$vtype)
vdata$vtype=ifelse(grepl("idae",vdata$var),
                   "host diversity",vdata$vtype)

## fix activity
vdata$vtype=ifelse(grepl("Diu|Noc",vdata$var),
                   "activity period",vdata$vtype)

## fix type
vdata$mtype=plyr::revalue(vdata$type,
                          c("binary"="italic(Bd)~occurrence",
                            "prevalence"="italic(Bd)~prevalence"))

## ggplot
# setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure 2.png",width=6.5,height=4,units="in",res=600)
ggplot(vdata[(vdata$rel.inf/100)>0.01,],
       aes(var,rel.inf/100,
           colour=vtype))+
  geom_segment(aes(x=var,xend=var,
                   y=rmin/100,yend=rmax/100))+
  geom_point(size=0.5)+
  th+
  facet_wrap(~mtype,labeller=label_parsed)+
  theme(axis.text.y=element_text(size=6),
        axis.text.x=element_text(size=8),
        legend.position="top",
        legend.margin=margin(b=-5),
        legend.text=element_text(size=7),
        legend.key.width=unit(0.3,"cm"))+
  coord_flip()+
  labs(y="relative importance",
       x=NULL)+
  guides(colour=guide_legend(override.aes=list(linetype=NA,
                                               size=0.5),
                             nrow=1,title=NULL))+
  scale_y_continuous(labels=scales::percent,
                     breaks=seq(0.01,0.15,by=0.03))+
  scale_colour_brewer(palette="Dark2")
dev.off()

## ranks
bvdata$orank=bvdata$rank
pvdata$prank=pvdata$rank

## rv
bvdata$orv=bvdata$rel.inf
pvdata$prv=pvdata$rel.inf

## merge and correlate
rdata=merge(bvdata[c("var","orank","orv")],
            pvdata[c("var","prank","prv")],
            by="var")
cor.test(rdata$orv,rdata$prv,
         method="spearman")

## remove zero importance
rdata$orv2=round(rdata$orv/100,2)
rdata$prv2=round(rdata$prv/100,2)
rdata$zero=ifelse(rdata$orv2==0 & rdata$prv2==0,1,0)

## recalculate
table(rdata$zero)
rdata2=rdata[!rdata$zero==1,]
cor.test(rdata2$orv,rdata2$prv,
         method="spearman")

## function for compiling across BRTs for a given predictor, all else equal
pdp_agg=function(mod,feature){
  
  ## get class
  cl=mod$mod$distribution$name
  
  ## ifelse
  if(cl=="gaussian"){
    
    ## plot function, no response
    pdep=plot(mod$mod,feature,
              return.grid=T,
              n.trees=mod$best,
              plot=F,
              continuous.resolution=200)
    
    ## convert yhat
    pdep$yhat=metafor::transf.ipft.hm(pdep$y,
                                      targs=list(ni=10^mod$traindata$log_N_tested_sum))
    
  }else{
    
    ## plot function, response
    pdep=plot(mod$mod,feature,
              return.grid=T,
              n.trees=mod$best,
              plot=F,prob=T,
              continuous.resolution=200,
              type="response")
    
    ## save yhat
    pdep$yhat=pdep$y
    
  }
  
  ## add seed
  pdep$seed=mod$seed
  
  ## save predictor
  pdep$predictor=pdep[feature][,1]
  
  ## order
  pdep=pdep[order(pdep$predictor),]
  
  ## get rank
  pdep$rank=1:nrow(pdep)
  
  ## class
  pdep$class=cl
  
  ## return
  return(pdep)
  
}

## get pdp means and hist
pdp_mean=function(bmods,feature){
  
  ## pdp_agg
  agg=do.call(rbind,lapply(bmods,function(x) pdp_agg(x,feature)))
  
  ## get element-wise means
  x=with(agg,tapply(predictor,rank,mean))
  y=with(agg,tapply(yhat,rank,mean))
  
  ## get element-wise min and max
  ymin=with(agg,tapply(yhat,rank,min))
  ymax=with(agg,tapply(yhat,rank,max))
  
  ## same for se
  yse=with(agg,tapply(yhat,rank,sciplot::se))
  
  ## make ci
  ylower=y-(1.96*yse)
  yupper=y+(1.96*yse)
  
  ## save as mean
  pmean=data.frame(predictor=x,yhat=y,
                   ymin=ymin,ymax=ymax,
                   yse=yse,ylower=ylower,yupper=yupper)
  
  ## get yrange
  yrange=range(agg$yhat,pmean$yhat,na.rm=T)
  
  ## get histogram
  hi=hist(set[feature][,1],breaks=30,plot=F)
  hi=with(hi,data.frame(breaks[1:(length(breaks)-1)],counts))
  names(hi)=c("mids","counts")
  
  ## save yrange1 and 2
  hi$yr1=yrange[1]
  hi$yr2=yrange[2]
  
  ## rescale
  hi$yend=plotrix::rescale(hi$counts,yrange)
  
  ## add names
  pmean$xvar=feature
  hi$xvar=feature
  
  ## get response
  dt=bmods[[1]]$mod$distribution$name
  
  ## y lab
  ylb=ifelse(dt=="bernoulli",
             "Bd~probability",
             "Bd~prevalence")
  
  ## add 
  pmean$resp=ylb
  hi$resp=ylb
  
  ## return
  return(list(pmean=pmean,
              hi=hi))
}

## sort Bd presence
bvdata=bvdata[order(bvdata$rel.inf,decreasing=T),]

## run function
p1=pdp_mean(brts,as.character(bvdata$var[1]))
p2=pdp_mean(brts,as.character(bvdata$var[2]))
p3=pdp_mean(brts,as.character(bvdata$var[3]))
p4=pdp_mean(brts,as.character(bvdata$var[4]))
p5=pdp_mean(brts,as.character(bvdata$var[5]))
p6=pdp_mean(brts,as.character(bvdata$var[6]))
p7=pdp_mean(brts,as.character(bvdata$var[7]))
p8=pdp_mean(brts,as.character(bvdata$var[8]))
p9=pdp_mean(brts,as.character(bvdata$var[9]))

## repeat for prevalence
w1=pdp_mean(wbrts,as.character(bvdata$var[1]))
w2=pdp_mean(wbrts,as.character(bvdata$var[2]))
w3=pdp_mean(wbrts,as.character(bvdata$var[3]))
w4=pdp_mean(wbrts,as.character(bvdata$var[4]))
w5=pdp_mean(wbrts,as.character(bvdata$var[5]))
w6=pdp_mean(wbrts,as.character(bvdata$var[6]))
w7=pdp_mean(wbrts,as.character(bvdata$var[7]))
w8=pdp_mean(wbrts,as.character(bvdata$var[8]))
w9=pdp_mean(wbrts,as.character(bvdata$var[9]))

## compile means and his
pset=rbind.data.frame(p1$pmean,
                      p2$pmean,
                      p3$pmean,
                      p4$pmean,
                      p5$pmean,
                      p6$pmean,
                      p7$pmean,
                      p8$pmean,
                      p9$pmean,
                      w1$pmean,
                      w2$pmean,
                      w3$pmean,
                      w4$pmean,
                      w5$pmean,
                      w6$pmean,
                      w7$pmean,
                      w8$pmean,
                      w9$pmean)
hset=rbind.data.frame(p1$hi,
                      p2$hi,
                      p3$hi,
                      p4$hi,
                      p5$hi,
                      p6$hi,
                      p7$hi,
                      p8$hi,
                      p9$hi,
                      w1$hi,
                      w2$hi,
                      w3$hi,
                      w4$hi,
                      w5$hi,
                      w6$hi,
                      w7$hi,
                      w8$hi,
                      w9$hi)

## fix labels
pset$xvar=factor(pset$xvar,
                 levels=as.character(bvdata$var)[1:9])
hset$xvar=factor(hset$xvar,
                 levels=as.character(bvdata$var)[1:9])

## fix response
pset$type=ifelse(pset$resp=="Bd~probability","binary","prevalence")
hset$type=ifelse(hset$resp=="Bd~probability","binary","prevalence")

## fix type
pset$mtype=plyr::revalue(pset$type,
                         c("binary"="italic(Bd)~occurrence",
                           "prevalence"="italic(Bd)~prevalence"))
hset$mtype=plyr::revalue(hset$type,
                         c("binary"="italic(Bd)~occurrence",
                           "prevalence"="italic(Bd)~prevalence"))

## fix labels
pset$xvar2=revalue(pset$xvar,
                   c("log_N_tested_sum"="log~sample~size",
                     "delta_prec"="Δ~precipitation",
                     "elevation"="elevation",
                     "delta_tmax"="Δ~Tmax",
                     "hfp2022"="human~footprint",
                     "log_richness"="log~richness",
                     "BodyLength_mm_mean"="body~length",
                     "FDis"="FDis",
                     "Arb_prop"="'%'~arboreal"))
hset$xvar2=revalue(hset$xvar,
                   c("log_N_tested_sum"="log~sample~size",
                     "delta_prec"="Δ~precipitation",
                     "elevation"="elevation",
                     "delta_tmax"="Δ~Tmax",
                     "hfp2022"="human~footprint",
                     "log_richness"="log~richness",
                     "BodyLength_mm_mean"="body~length",
                     "FDis"="FDis",
                     "Arb_prop"="'%'~arboreal"))

## ggplot it
setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure 3.png",width=10,height=6,units="in",res=300)
ggplot(pset,aes(predictor,yhat))+
  
  ## add histogram
  geom_segment(data=hset,inherit.aes=F,
               aes(x=mids,xend=mids,
                   y=yr1,
                   yend=yend),
               size=1,colour="grey",alpha=0.25)+
  
  ## ribbon
  geom_ribbon(aes(ymin=ylower,ymax=yupper,fill=mtype),alpha=0.25,colour=NA)+
  
  ## add mean
  geom_line(size=1,inherit.aes=F,
            aes(predictor,yhat,colour=mtype))+
  
  ## theme
  th+
  labs(x=NULL,y=NULL)+
  guides(colour="none",fill="none")+
  scale_colour_brewer(palette="Dark2")+
  scale_fill_brewer(palette="Dark2")+
  scale_y_continuous(labels=scales::number_format(accuracy=0.01))+
  ggh4x::facet_grid2(mtype~xvar2,scales="free",
                     labeller=label_parsed,
                     independent="y",switch="both")+
  scale_x_continuous(n.breaks=4)+
  theme(axis.text=element_text(size=6),
        strip.text=element_text(size=8),
        strip.placement="outside",
        strip.background=element_blank())
dev.off()

## interaction stacking function
istack=function(x,mod){
  
  ## get model
  mtmp=mod[[x]]
  
  ## get H2
  htmp=mtmp$h2stat
  
  ## add seed
  htmp$seed=mtmp$seed
  rownames(htmp)=NULL
  
  ## return
  return(htmp)
}

## apply to brts
bidata=lapply(1:length(brts),function(x) istack(x,brts))
bidata=do.call(rbind.data.frame,bidata)

## aggregate mean
bidata=data.frame(aggregate(H2~int,data=bidata,mean),
                  aggregate(H2~int,data=bidata,sciplot::se)["H2"])
names(bidata)=c("int","H2","H2se")

## add type
bidata$type="binary"

## repeat
pidata=lapply(1:length(wbrts),function(x) istack(x,wbrts))
pidata=do.call(rbind.data.frame,pidata)
pidata=data.frame(aggregate(H2~int,data=pidata,mean),
                  aggregate(H2~int,data=pidata,sciplot::se)["H2"])
names(pidata)=c("int","H2","H2se")
pidata$type="prevalence"

## combine
idata=rbind.data.frame(bidata,pidata)

## make rmin and rmax
idata$hmin=idata$H2-(1.96*idata$H2se)
idata$hmax=idata$H2+(1.96*idata$H2se)

## sort
idata=idata[order(idata$H2),]
#idata$int=factor(idata$int,levels=idata$int)

## tmp
tmp=idata[!idata$H2<0.01,]
tmp$int=tidytext::reorder_within(tmp$int,tmp$H2,tmp$type)

## fix type
tmp$mtype=plyr::revalue(tmp$type,
                        c("binary"="italic(Bd)~occurrence",
                          "prevalence"="italic(Bd)~prevalence"))

## plot
setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure S3.png",width=5,height=5,units="in",res=300)
ggplot(tmp,aes(int,H2))+
  geom_segment(aes(x=int,xend=int,
                   y=hmin,yend=hmax))+
  facet_wrap(~mtype,nrow=2,
             scales="free_y",
             space="free_y",
             labeller=label_parsed)+
  geom_point(size=1)+
  th+
  theme(axis.text.y=element_text(size=6),
        axis.text.x=element_text(size=8))+
  coord_flip()+
  labs(y=expression(italic(H)*"²"[italic(j)*","*italic(k)] * " statistic"),
       x=NULL)+
  scale_y_continuous(labels=scales::percent,
                     n.breaks=5,
                     breaks=seq(0.01,0.1,by=0.02))+
  tidytext::scale_x_reordered()
dev.off()

## compile pdps for two predictors
pdp_agg2=function(mod,feature1,feature2){
  
  # make grid
  n=100
  x1=mod$traindata[feature1][,1]
  x2=mod$traindata[feature2][,1]
  v1=seq(min(x1,na.rm=T),max(x1,na.rm=T),l=n)
  
  ## ifelse
  if(class(x2)=="factor"){
    x2=x2[!is.na(x2)]
    v2=unique(x2,na.rm=T)
  }else{
    v2=as.numeric(quantile(x2,na.rm=T))
  }
  
  ## expand grid
  pgrid=expand.grid(v1,v2)
  names(pgrid)=c(feature1,feature2)
  
  ## get dist
  dt=mod$mod$distribution$name
  
  ## if for predict()
  if(dt=="gaussian"){
    
    ## plot function, prob = F
    pdep=pdp::partial(mod$mod,
                      pred.var=c(feature1,feature2),
                      n.trees=mod$best,
                      plot=F,prob=F,
                      pred.grid=pgrid,
                      #grid.resolution=50,
                      train=mod$traindata)
    
    ## convert yhat
    pdep$yhat=metafor::transf.ipft.hm(pdep$yhat,
                                      targs=list(ni=10^mod$traindata$log_N_tested_sum))
    
  }else{
    
    ## plot function, prob = T
    pdep=pdp::partial(mod$mod,
                      pred.var=c(feature1,feature2),
                      n.trees=mod$best,
                      plot=F,prob=T,
                      pred.grid=pgrid,
                      #grid.resolution=50,
                      train=mod$traindata)
  }
  
  ## add seed
  pdep$seed=mod$seed
  
  ## save predictor
  pdep$feature1=pdep[feature1][,1]
  pdep$feature2=pdep[feature2][,1]
  
  ## order
  pdep=pdep[order(pdep$feature1),]
  
  ## get rank
  pdep$rank=1:nrow(pdep)
  
  ## save yhat
  pdep$yhat=pdep$y
  
  ## return
  return(pdep)
  
}

## function to take element-wise means
pdp_means=function(bmods,int){
  
  ## split int
  is=strsplit(as.character(int),":")
  feature1=sapply(is,function(x) x[1])
  feature2=sapply(is,function(x) x[2])
  
  ## fix order
  if(class(bmods[[1]]$traindata[feature1][,1])%in%c("character","factor")){
    
    ## flip is
    tmp=rev(is[[1]])
    feature1=tmp[1]
    feature2=tmp[2]
  }else{
    feature1=feature1
    feature2=feature2
  }
  
  ## pdp_agg
  agg=do.call(rbind,lapply(bmods,function(x) pdp_agg2(x,feature1,feature2)))
  
  ## get element-wise means
  y=with(agg,tapply(yhat,rank,mean))
  x1=with(agg,tapply(feature1,rank,mean))
  
  ## if feature2 is categorical
  if(class(agg$feature2)%in%c("character","factor")){
    x2=agg[1:length(x1),]$feature2
  }else{
    x2=with(agg,tapply(feature2,rank,mean))
  }
  
  ## get element-wise min and max
  ymin=with(agg,tapply(yhat,rank,min))
  ymax=with(agg,tapply(yhat,rank,max))
  
  ## same for se
  yse=with(agg,tapply(yhat,rank,sciplot::se))
  
  ## make ci
  ylower=y-(1.96*yse)
  yupper=y+(1.96*yse)
  
  ## save as mean
  pmean=data.frame(feature1=x1,
                   feature2=x2,
                   yhat=y,
                   ymin=ymin,
                   ymax=ymax,
                   yse=yse,
                   ylower=ylower,
                   yupper=yupper)
  
  ## round quantiles for presentation
  if(class(pmean$feature2)%in%c("character","factor")){
    pmean$f2=factor(pmean$feature2)
  }else{
    pmean$f2=round(pmean$feature2,1)
    pmean$f2=factor(pmean$f2)
    
  }
  
  ## revalue quantiles into just 1:5
  pmean$quantile=factor(as.numeric(pmean$f2))
  
  ## add names
  pmean$xvar=feature1
  pmean$quant=feature2
  
  ## return
  return(pmean)
  
}

## run on top interactions for occurrence
bidata=bidata[order(bidata$H2,decreasing=T),]
pm1=pdp_means(brts,as.character(bidata$int[1]))
pm2=pdp_means(brts,as.character(bidata$int[2]))
pm3=pdp_means(brts,as.character(bidata$int[7]))
pm4=pdp_means(brts,as.character(bidata$int[9]))
pm5=pdp_means(brts,as.character(bidata$int[10]))
pm6=pdp_means(brts,as.character(bidata$int[13]))

## combine
pms=rbind.data.frame(pm1,pm2,pm3,
                     pm4,pm5,pm6)

## fix labels
pms$xvar2=plyr::revalue(pms$xvar,
                        c("delta_prec"="Δ precipitation",
                          "hfp2022"="human footprint"))
pms$quant2=plyr::revalue(pms$quant,
                         c("BodyLength_mm_mean"="body length",
                           "log_richness"="log richness"))

## Bd occ interactions
setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure 4.png",width=6,height=5,units="in",res=300)
ggplot(pms,aes(feature1,yhat,
               group=quantile,
               colour=quantile,
               fill=quantile))+
  
  ## facet
  facet_grid(quant2~xvar2,
             scales="free_x",
             switch="x")+
  
  ## CI ribbon
  geom_ribbon(aes(ymin=ylower,
                  ymax=yupper),
              alpha=0.25,colour=NA)+
  
  ## mean effect
  geom_line(size=0.5)+
  
  ## theme
  th+
  labs(y=expression(paste("probability of ",italic(Bd)," occurrence")),
       x=NULL)+
  theme(strip.placement="outside",
        strip.background.x=element_blank())+
  scale_y_continuous(labels=scales::number_format(accuracy=0.01))+
  theme(legend.position="top")+
  guides(colour=guide_legend(title="interaction quantile"),
         fill=guide_legend(title="interaction quantile"))+
  scale_colour_viridis_d(option="magma",end=0.8)+
  scale_fill_viridis_d(option="magma",end=0.8)
dev.off()

## repeat for prevalence
pidata=pidata[order(pidata$H2,decreasing=T),]
pm1=pdp_means(wbrts,as.character(pidata$int[1]))
pm2=pdp_means(wbrts,as.character(pidata$int[3]))
pm3=pdp_means(wbrts,as.character(pidata$int[4]))
pm4=pdp_means(wbrts,as.character(pidata$int[5]))
pm5=pdp_means(wbrts,as.character(pidata$int[6]))
pm6=pdp_means(wbrts,as.character(pidata$int[7]))

## combine
pms=rbind.data.frame(pm1,pm2,pm3,
                     pm4,pm5,pm6)

## fix labels
pms$xvar2=plyr::revalue(pms$xvar,
                        c("delta_prec"="Δ precipitation",
                          "hfp2022"="human footprint",
                          "delta_tmax"="Δ Tmax",
                          "BodyLength_mm_mean"="body length"))
pms$quant2=plyr::revalue(pms$quant,
                         c("BodyLength_mm_mean"="body length",
                           "log_richness"="log richness"))

## Bd prevalence interactions
setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure S4.png",width=6,height=5,units="in",res=300)
ggplot(pms,aes(feature1,yhat,
               group=quantile,
               colour=quantile,
               fill=quantile))+
  
  ## facet
  facet_grid(quant2~xvar2,
             scales="free_x",
             switch="x")+
  
  ## CI ribbon
  geom_ribbon(aes(ymin=ylower,
                  ymax=yupper),
              alpha=0.25,colour=NA)+
  
  ## mean effect
  geom_line(size=0.5)+
  
  ## theme
  th+
  labs(y=expression(paste("predicted ",italic(Bd)," prevalence")),
       x=NULL)+
  theme(strip.placement="outside",
        strip.background.x=element_blank())+
  scale_y_continuous(labels=scales::number_format(accuracy=0.1))+
  theme(legend.position="top")+
  guides(colour=guide_legend(title="binary feature or interaction quantile"),
         fill=guide_legend(title="binary feature or interaction quantile"))+
  scale_colour_viridis_d(option="magma",end=0.8)+
  scale_fill_viridis_d(option="magma",end=0.8)
dev.off()

## average predictions
apreds=lapply(brts,function(x) x$predict)
apreds=do.call(rbind,apreds)

## aggregate
apreds=data.frame(aggregate(pred_samp~cell_id+x+y,data=apreds,mean),
                  aggregate(pred_samp~cell_id+x+y,data=apreds,sciplot::se)[,4])
names(apreds)=c("cell_id","x","y",
                "pred_mean",
                "pred_mse")

## repeat for prev
wpreds=lapply(wbrts,function(x) x$predict)
wpreds=do.call(rbind,wpreds)

## back-trans
wpreds$bprev=metafor::transf.ipft(wpreds$pred_samp,wpreds$N_tested_sum)

## aggregate
wpreds=data.frame(aggregate(bprev~cell_id+x+y,data=wpreds,mean),
                  aggregate(bprev~cell_id+x+y,data=wpreds,sciplot::se)[,4])
names(wpreds)=c("cell_id","x","y",
                "bprev_mean",
                "bprev_se")

## merge bd
apreds=merge(apreds,data[c("cell_id","Bd")],by="cell_id")
wpreds=merge(wpreds,data[c("cell_id","Bd","prevalence")],by="cell_id")

## add strata
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/")
tmp=read.csv("FINAL_merged_bycell_data_climate_FD_rich_family_prop_traits_CLEAN_cell_id_CONTINENT.csv")
tmp=tmp[c("cell_id","x","y","continente_extraido")]
tmp$continent=tmp$continente_extraido
tmp$continente_extraido=NULL

## merge both predictions
pset=merge(apreds[c("cell_id","x","y",
                    "pred_mean",
                    "pred_mse")],
           wpreds[c("cell_id",
                    "bprev_mean","bprev_se",
                    "Bd")],
           by="cell_id")
pset=merge(pset,tmp[c("cell_id","continent")],
           by="cell_id",all.x=T)

## fix label
pset$type=plyr::revalue(factor(pset$Bd),
                        c("0"="italic(Bd)~absent",
                          "1"="italic(Bd)~present"))

## fix continent
pset$cont2=gsub(" ","~",pset$continent)

## overall correlation
cor.test(pset$pred_mean,pset$bprev_mean,method="spearman")

## regional correlation
cregion=function(reg){
  
  ## subset pset
  tmp=pset[pset$continent==reg,]
  cr=cor.test(tmp$pred_mean,tmp$bprev_mean,method="spearman")
  
  ## save results
  res=data.frame(continent=reg,
                 rho=cr$estimate,
                 p=cr$p.value)
  return(res)
}

## run function
cres=lapply(unique(pset$continent),cregion)
cres=do.call(rbind.data.frame,cres)
rownames(cres)=NULL
range(cres$rho)
mean(cres$rho)
sciplot::se(cres$rho)

## do cells with high probabilities have high predicted prev
setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure S5.png",width=6.5,height=3.5,units="in",res=300)
ggplot(pset,aes(pred_mean,bprev_mean,colour=continent))+
  geom_point(size=0.5,alpha=0.5)+
  th+
  theme(axis.text=element_text(size=7),
        strip.text=element_text(size=8))+
  facet_grid(type~cont2,
             labeller=label_parsed)+
  guides(colour="none")+
  scale_color_brewer(palette="Dark2")+
  scale_x_continuous(breaks=seq(0.1,1,by=0.3))+
  labs(x=expression(paste("predicted ",italic(Bd)," probability")),
       y=expression(paste("predicted ",italic(Bd)," prevalence")))
dev.off()

## TSS
to=optimal.thresholds(data.frame(pset[,c('cell_id','Bd','pred_mean')]),
                      #threshold=seq(0,1,l=1000),
                      opt.methods=3,
                      #req.sens=0.95,
                      na.rm=TRUE)
to
pset$bin=ifelse(pset$pred_mean>to$pred_mean,1,0)
table(pset$bin)
table(pset$Bd)

## fix continent
pset$continent=factor(pset$continent)

## only novel
pset$novel=ifelse(pset$bin==1 & pset$Bd==0,"0|1","other")

## fpos
pset$fpos=ifelse(pset$bin==0 & pset$Bd==1,"1|0","other")

## make new variable
pset$cat=ifelse(pset$fpos!="other" | pset$novel!="other","unknown","known")

## prepare for plot
pset$fBd=factor(pset$Bd)
pset$state=ifelse(pset$Bd==0,"negative","positive")
pset$cat2=ifelse(pset$cat=="known","true","false")
pset$cat2=factor(pset$cat2,levels=c("true","false"))

## figure
setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure S6.png",width=5,height=5,units="in",res=300)
ggplot(pset,aes(state,pred_mean))+
  geom_jitter(aes(colour=pred_mean),alpha=0.25,size=1)+
  scale_colour_viridis_c(option="B")+
  th+
  geom_hline(yintercept=to$pred_mean,linetype=2)+
  facet_grid(state~cat2)+
  guides(colour="none")+
  labs(y=expression(paste("predicted probability of ",italic(Bd))),
       x=expression(paste("observed ",italic(Bd)," occurrence")))
dev.off()

## zero-only
zset=pset[pset$Bd==0,]
table(zset$bin)
prop.table(table(zset$bin))

## gam on zeroes
mod=gam(bin~continent+s(x,y,bs="sos",k=10),
        data=zset,
        family=binomial,method="REML")
fit=visreg::visreg(mod,"continent",
                   scale="response",plot=F)$fit

## contrasts
emmeans::emmeans(mod,pairwise~continent,level=0.95,adjust="BH",type="response")
summary(mod)

## sort and level continent
fit=fit[order(fit$visregFit),]
fit$continent=factor(fit$continent,
                     levels=fit$continent)
lvl=levels(fit$continent)

## plot
setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure S7.png",width=5,height=4,units="in",res=600)
ggplot(fit,aes(continent))+
  th+
  geom_segment(aes(x=continent,xend=continent,
                   y=visregLwr,yend=visregUpr),
               size=0.5)+
  geom_point(aes(y=visregFit),size=1)+
  #scale_y_log10()+
  labs(x=NULL,
       y=expression(paste("probability of ",italic(Bd)," presence in ",italic(Bd),"-negative cells")))+
  coord_flip()
dev.off()

## prev map simple
ggplot(zset[zset$bin==1,],aes(x,y,colour=bprev_mean))+
  geom_tile(size=0.5)+
  th+
  facet_wrap(~continent,scales="free")+
  coord_cartesian()+
  scale_colour_viridis_c(option="magma")

## worldmap
wdata=map_data("world")

## make breaks for bivariate map
library(biscale)
zset$invSE=1/zset$bprev_se
tmp=zset[!is.infinite(zset$invSE),]
tmp=tmp[tmp$bin==1,]
z2=bi_class(tmp,x=bprev_mean,y=invSE,style="quantile",dim=3)

## make legend
legend <- bi_legend(pal = "GrPink",
                    dim = 3,
                    xlab = "% Bd+",
                    ylab = "1/SE",
                    size = 8)+
  theme(plot.margin = margin(0, 0, 0, 0, "cm"))

## plot
p=ggplot()+
  geom_polygon(data=wdata,aes(x=long,y=lat,group=group),
               fill="grey90",colour="black",size=0.2)+
  #facet_wrap(~continent,scales="free")+
  th+
  cowplot::theme_map()+
  coord_cartesian()+
  labs(x=NULL,y=NULL)+
  
  ## add predictions
  geom_tile(data=z2,
            aes(x,y,colour=bi_class),
            size=0.5,show.legend=F)+
  bi_scale_fill(pal="GrPink")+
  bi_scale_color(pal="GrPink")
## fix legend
legend2=legend+
  labs(x=expression(paste("% ",italic(Bd)," +")))

## draw with legend
library(cowplot)
# setwd("~/Library/CloudStorage/OneDrive-UniversityofOklahoma/Becker Lab/Sub-projects/Bd BRT/figures")
png("Figure 5.png",width=9,height=5,units="in",res=600)
ggdraw()+
  draw_plot(p,0,0,1,1)+
draw_plot(legend2,0,0.2,0.3,0.3)
dev.off()

## zoom into North America
p2=p+
  coord_cartesian(xlim=c(-130,-70),
                  ylim=c(15,50))
png("Figure S8.png",width=5,height=4,units="in",res=600)
ggdraw()+
  draw_plot(p2,0,0,1,1)+
  draw_plot(legend2,0,0.05,0.3,0.3)
dev.off()

## zoom into South America
p2=p+
  coord_cartesian(xlim=c(-90,-20),
                  ylim=c(-10,-55))
png("Figure S9.png",width=5,height=4,units="in",res=600)
ggdraw()+
  draw_plot(p2,0,0,1,1)+
  draw_plot(legend2,0.7,0.1,0.3,0.3)
dev.off()

## zoom into Korea
p2=p+
  coord_cartesian(xlim=c(115,135),
                  ylim=c(30,40))
png("Figure S10.png",width=5,height=4,units="in",res=600)
ggdraw()+
  draw_plot(p2,0,0,1,1)+
  draw_plot(legend2,0.7,0.1,0.3,0.3)
dev.off()

