##**********************************************************************
##  Calibration of marginal probabilities in verbal autopsy         ####
##   Analyse results of simulations
##  James Liley, Nathan Higgins, Eilidh Cowan                                                         
##  2025-2026                                                              
##**********************************************************************


##**********************************************************************
##  Functions, packages, scripts, data                              ####
##**********************************************************************

# Packages
library(openVA)           # Standard VA suite
library(nbc4va)           # Naive Bayes VA
library(mnormt)           # Multivariate normal distribution
library(SPARRAfairness)   # ROC curves
library(latex2exp)        # Plotting
library(approxcdf)        # Fast approximation of normal CDF

# Run in a working directory containing folders:
#  R: containing scripts
#  results: to contain plots
#  images: to contain .RData objects with simulation outputs
#  RData: to contain .RData objects for setting up simulation
# setwd(".")

# Main functions: to be incorporated in an R package in time
source("R/simulations.R")



##**********************************************************************
##  Switches and settings                                           ####
##**********************************************************************

# Random seed
seed=3726152
set.seed(seed)


# Directories
d_data="images/"
d_save="results/" # directory in which to save results

# Legend names
lname=c("IE","V","C","A2","A3")

##**********************************************************************
##  Read simulation results and move to table                       ####
##**********************************************************************


resp=list()
lxp=list.files(d_data,pattern="pert*",full.names=TRUE)
nx=c()
for (i in 1:length(lxp)) {
  load(lxp[i])
  resp[[i]]=output_list
  nx[i]=basename(lxp[i])
}
names(resp)=nx


# Reconstruction simulations
lxr=list.files(d_data,pattern="rec*",full.names=TRUE)
nx=c()
resr=list()
for (i in 1:length(lxr)) {
  load(lxr[i])
  resr[[i]]=output_list
  nx[i]=basename(lxr[i])
}
names(resr)=nx


# Search simulations
lxs=list.files(d_data,pattern="sch*",full.names=TRUE)
nx=c()
ress=list()
ind=1
for (i in 1:length(lxs)) {
  tryCatch({load(lxs[i])
  ress[[ind]]=output_list
  nx[ind]=basename(lxs[i])
  ind=ind+1
  },error=function(e) {}, finally={})
}
names(ress)=nx


##**********************************************************************
##  General comparison against perturbed probbase                   ####
##**********************************************************************

# Summary table
id=names(resp)
seed=unlist(lapply(resp,function(x) x$seed))
nsim=unlist(lapply(resp,function(x) x$nsim))
ndv=unlist(lapply(resp,function(x) length(x$dv)))
vtype=unlist(lapply(resp,function(x) x$va_mode))
atype=unlist(lapply(resp,function(x) if ("ci_asm" %in% names(x)) x$ci_asm else 1))
ptab=data.frame(id,seed,nsim,ndv,vtype,atype)
rownames(ptab)=NULL
uv=unique(c(ptab$vtype))

# With real probbase and calibrated VA algorithm
ie_real=unlist(lapply(resp,function(x) x$s_real[1]))
v_real=unlist(lapply(resp,function(x) x$s_real[2]))
c_real=unlist(lapply(resp,function(x) x$s_real[3]))
a2_real=unlist(lapply(resp,function(x) x$s_real[4]))
a3_real=unlist(lapply(resp,function(x) x$s_real[5]))
ptab=cbind(ptab,ie_real,v_real,c_real,a2_real,a3_real)

# Quantile amongst perturbed samples
iname=names(resp[[1]]$rec_tab)
jname=c("ie","v","c","a2","a3")
for (ii in 1:3) {
  suff=iname[ii]
  dt=c()
  for (jj in 1:5) {
    x=unlist(lapply(resp,function(x) ecdf(x$rec_tab[[ii]][,jj])(x$s_real[jj])))
    dt=cbind(dt,x)
  }
  colnames(dt)=paste0(jname,"_",suff)
  ptab=cbind(ptab,dt)
}

# Plot summaries
alpha=0.95 # confidence envelope width
if (!file.exists(paste0(d_save,"quantiles/"))) dir.create(paste0(d_save,"quantiles/"))
if (!file.exists(paste0(d_save,"quantiles/individual/"))) dir.create(paste0(d_save,"quantiles/individual/"))
if (!file.exists(paste0(d_save,"quantiles/combined"))) dir.create(paste0(d_save,"quantiles/combined/"))
fname=c("Imputation error","Viability","Coherence","Two-way agreement","Three-way agreement")
gname=c("random probbase","all perturbed","20 perturbed")
lsum=list()
for (a in 0:1) {
  lsumx=list()
  for (u in 1:length(uv)) {
    w=which(ptab$vtype==uv[u] & ptab$atype==a)
    lsumuv=list()
    for (m in 1:5) {
      lm=list()
      for (i in 1:3) {
        sname=paste0(uv[u],"_",jname[m],"_",iname[i],"_asm",a)
        pdf(paste0(d_save,"quantiles/individual/",sname,".pdf"))
        xname=paste0(jname[m],"_",iname[i])
        plot(0,type="n",xlim=c(0,max(ptab$nsim)),ylim=c(0,1),
             xlab="Number of VA interviews",
             ylab="Quantile amongst perturbed samples",
             main=paste0(fname[m],", ",gname[i],", using ",uv[u],", ",c("no CI", "CI")[1+a]))
        x=ptab$nsim[w]
        y=ptab[w,xname]
        ox=order(x); x=x[ox]; y=y[ox]
        points(x,y,pch=16,cex=0.5)
        
        # LOESS fit with 95% confidence envelope
        lx=loess(y~x); 
        plx=predict(lx,se=T) 
        qv=qt(1-(alpha/2),plx$df); lx=lx$fit; qse=plx$se
        xp=c(x,rev(x)); yp=c(lx+qv*qse,rev(lx-qv*qse))
        polygon(xp,yp,col="red",border=NA)
        lines(x,lx,col="red",lwd=3)
        
        # Save
        lm[[i]]=list(x=x,y=y,lx=lx,xp=xp,yp=yp)
        dev.off()
      }
      lsumuv[[m]]=lm
    }
    lsumx[[u]]=lsumuv
  }
  lsum[[1+a]]=lsumx
}

## Combined plot
for (i in 1:3) {
  for (a in 0:1) {
    for (u in 1:length(uv)) {
      sname=paste0(uv[u],"_combined_",iname[i],"_asm",a)
      pdf(paste0(d_save,"quantiles/combined/",sname,".pdf"))
      
      plot(0,type="n",xlim=c(0,max(ptab$nsim)),ylim=c(0,1),
           xlab="Number of VA interviews",
           ylab="Quantile amongst perturbed samples",
           main=paste0("Quantiles amongst samples; ", gname[i],"; ",uv[u]))
      
      for (m in 1:5) {
        sub=lsum[[1+a]][[u]][[m]][[i]]
        polygon(sub$xp,sub$yp,col=m,border=NA)
        lines(sub$x,sub$lx,col=m,lwd=3)
      }
      legend("topright",lname,col=1:5,lty=1,lwd=3)
      dev.off()
    }
  }
}



##**********************************************************************
##  Reconstruction                                                  ####
##**********************************************************************

jname=c("ie","v","c","a2","a3")
kname=c("imputation_error","viability","coherence","a2","a3")
fname=c("Imputation error","Viability","Coherence","Two-way agreement","Three-way agreement")



# Summary table
id=names(resr)
seed=unlist(lapply(resr,function(x) x$seed))
nsim=unlist(lapply(resr,function(x) x$nsim))
ndv=unlist(lapply(resr,function(x) length(x$dv)))
vtype=unlist(lapply(resr,function(x) x$va_mode))
atype=unlist(lapply(resr,function(x) if ("ci_asm" %in% names(x)) x$ci_asm else 1))
rtab=data.frame(id,seed,nsim,ndv,vtype,atype)
rownames(rtab)=NULL
uv=unique(c(rtab$vtype))


adif=c(); cnames=c()
loss=function(y1,y2) mean(abs(y1-y2))
for (i in 1:length(jname)) {
  dif=unlist(lapply(resr,function(x) {
    yt=x$p_true
    obj=x[[paste0("ox_",kname[i])]]
    out=NA
    if (!is.null(obj)) out=loss(obj$par,yt) 
    return(out)
  }))
  n_iter=unlist(lapply(resr,function(x) {
    obj=x[[paste0("ox_",kname[i])]]
    out=NA
    if (!is.null(obj)) out=obj$counts[1]
    return(out)
  }))
  adif=cbind(adif,dif,n_iter)
  cnames=c(cnames,paste0("d_",jname[i]),paste0("n_",jname[i]))
}
colnames(adif)=cnames
rtab=cbind(rtab,adif)


# Plot summaries
if (!file.exists(paste0(d_save,"reconstruction/"))) dir.create(paste0(d_save,"reconstruction/"))
if (!file.exists(paste0(d_save,"reconstruction/individual/"))) dir.create(paste0(d_save,"reconstruction/individual/"))
if (!file.exists(paste0(d_save,"reconstruction/combined"))) dir.create(paste0(d_save,"reconstruction/combined/"))
fname=c("Imputation error","Viability","Coherence","Two-way agreement","Three-way agreement")
for (a in 0:1) {
  for (u in 1:length(uv)) {
  w=which(rtab$vtype==uv[u] & rtab$atype==a)
  for (m in 1:5) {
    sname=paste0("error_",uv[u],"_",jname[m],"_asm",a)
    pdf(paste0(d_save,"reconstruction/individual/",sname,".pdf"))
    xname=paste0("d_",jname[m])
    plot(0,type="n",xlim=c(0,max(ptab$nsim)),ylim=c(0,1/2),
         xlab="Number of VA interviews",
         ylab="Error on reconstruction",
         main=paste0(fname[m],", using ",uv[u]))
    x=rtab$nsim[w]
    y=rtab[w,xname]
    z=rtab$ndv[w]
    ww=which(is.finite(y)); x=x[ww]; y=y[ww]; z=z[ww]
    points(x,y,pch=16,cex=0.5)
    subr=list(2:5,6:10,11:15,16:20)
    for (ii in 1:length(subr)) {
      sub=which(z %in% subr[[ii]])
      xs=x[sub]; ys=y[sub]; 
      ox=order(xs); xs=xs[ox]; ys=ys[ox]
      points(xs,ys,col=1+ii,pch=16,cex=0.5)
      
      # Add LOESS fit and confidence bands
      lxs=loess(ys~xs); 
      plxs=predict(lxs,se=T)
      lxsf=lxs$fitted; 
      qv=qt(1-(alpha/2),plxs$df); qse=plxs$se
      xp=c(xs,rev(xs)); yp=c(lxsf+qv*qse,rev(lxsf-qv*qse))
      polygon(xp,yp,col=1+ii,border=NA)
      lines(xs,lxsf,col=1+ii,lwd=3)
      
      
      #lines(xs[ox],lxs$fitted[ox],col=1+ii,lwd=3)
    }
    legend("topright",c("2:5","6:10","11:15","16:20"),col=1+(1:length(subr)),lty=1,lwd=3)
    dev.off()
  }
  
  sname_combined=paste0("error_",uv[u],"_combined","_asm",a)
  pdf(paste0(d_save,"reconstruction/combined/",sname_combined,".pdf"))
  plot(0,type="n",xlim=c(0,max(ptab$nsim)),ylim=c(0,1/2),
       xlab="Number of VA interviews",
       ylab="Error on reconstruction",
       main=paste0("Using ",uv[u],", ",c("no CI", "CI")[1+a]))
  for (j in 1:length(jname)) {
    xname=paste0("d_",jname[j])
    x=rtab$nsim[w]
    y=rtab[w,xname]
    ww=which(is.finite(y)); x=x[ww]; y=y[ww]; 

    ox=order(x); xs=x[ox]; ys=y[ox]

    # Add LOESS fit and confidence bands
    lxs=loess(ys~xs); 
    plxs=predict(lxs,se=T)
    lxsf=lxs$fitted; 
    qv=qt(1-(alpha/2),plxs$df); qse=plxs$se
    xp=c(xs,rev(xs)); yp=c(lxsf+qv*qse,rev(lxsf-qv*qse))
    polygon(xp,yp,col=j,border=NA)
    lines(xs,lxsf,col=j,lwd=3)
  }
  legend("topright",lname,col=1:5,lty=1,lwd=3)
  dev.off()
  }
}
  
  



##**********************************************************************
##  Search                                                          ####
##**********************************************************************

# Summary table
id=nx
seed=unlist(lapply(ress,function(x) x$seed))
nsim=unlist(lapply(ress,function(x) x$nsim))
ndv=unlist(lapply(ress,function(x) x$dv))
np=unlist(lapply(ress,function(x) length(x$perturbed)))
plev=unlist(lapply(ress,function(x) x$pertubation_level))
vtype=unlist(lapply(ress,function(x) x$va_mode))
jname=c("ie","v","c","a2","a3")
xtype=unlist(lapply(ress,function(x) x$w_rec))
atype=unlist(lapply(ress,function(x) if ("ci_asm" %in% names(x)) x$ci_asm else 1))
stab=data.frame(id,seed,nsim,ndv,np,plev,vtype,xtype,atype)
rownames(stab)=NULL


# Combine all attempted reconstructions.
nmax=sum(unlist(lapply(ress,function(x) length(which(x$fd_mat[[x$w_rec]] > -0.5)))))

seed=rep(0,nmax)
nsim=rep(0,nmax)
va_mode=rep("",nmax)
xtype=rep(0,nmax)
atype=rep(0,nmax)
epsilon=rep(0,nmax)
plev=rep(0,nmax)
pbp=rep(0,nmax)
pbt=rep(0,nmax)
yfd=rep(0,nmax)
yfit=rep(0,nmax)
ind=1
for (i in 1:length(ress)) {
  x=ress[[i]]
  xx=x$w_rec
  w=which(x$fd_mat[[xx]] > -0.5)
  nn=length(w)
  if (nn>2) {
    sub=ind:(ind+nn-1)
    seed[sub]=rep(x$seed,nn)
    nsim[sub]=rep(x$nsim,nn)
    va_mode[sub]=rep(x$va_mode,nn)
    xtype[sub]=rep(x$w_rec,nn)
    atype[sub]=rep(stab$atype[i],nn)
    epsilon[sub]=rep(x$epsilon,nn)
    pbp[sub]=x$probbase_perturbed[w]
    pbt[sub]=x$probbase[w]
    yfd[sub]=x$fd_mat[[xx]][w]
    yfit[sub]=x$fit_mat[[xx]][w]
    ind=ind+nn
  } 
 # if ((i %% 100)==0) print(i)
}
rec=data.frame(seed=seed,
               nsim=nsim,
               va_mode=va_mode,
               xtype=xtype,
               atype=atype,
               eps=epsilon,
               plev=plev,
               pbp=pbp,
               pbt=pbt,
               yfd=yfd,
               yfit=yfit)


# Plots
f2name=lname
if (!file.exists(paste0(d_save,"search/"))) dir.create(paste0(d_save,"search/"))
if (!file.exists(paste0(d_save,"search/"))) dir.create(paste0(d_save,"search/"))

for (a in 0:1) {
  for (xt in c(5,10,20)) {
    if (!file.exists(paste0(d_save,"search/t",xt))) dir.create(paste0(d_save,"search/t",xt))
    thresh=xt/100
    
    
    for (vt in uv) {
      sname1=paste0(d_save,"search/t",xt,"/roc_",vt,"_thr",xt,"_asm",a,"_fit.pdf")
      
      pdf(sname1,width=5,height=5)
      auclist=rep(0,5)
      for (j in 1:5) {  
        w1=which(rec$va_mode==vt & rec$xtype==j & rec$atype==a)
        x=(rec$pbp-rec$pbt)[w1]
        y2=rec$pbp[w1]-rec$yfit[w1]
        g=suppressWarnings(getroc(abs(x)>thresh,abs(y2)))
        auclist[j]=signif(g$auc,digits=2)
        if (j==1) plot(g,col="black") else lines(1-g$spec,g$sens,col=j)
      }
      legend("bottomright",paste0("(",auclist,") ",f2name),col=1:5,lty=1,bty="n")
      dev.off()
      
      sname2=paste0(d_save,"search/t",xt,"/roc_",vt,"_thr",xt,"_asm",a,"_fd.pdf")
      
      pdf(sname2,width=5,height=5)
      auclist=rep(0,5)
      for (j in 1:5) {  
        w1=which(rec$va_mode==vt & rec$xtype==j )
        x=(rec$pbp-rec$pbt)[w1]
        y1=abs(rec$yfd[w1])
        g=suppressWarnings(getroc(abs(x)>thresh,abs(y1)))
        auclist[j]=signif(g$auc,digits=2)
        if (j==1) plot(g,col="black") else lines(1-g$spec,g$sens,col=j)
      }
      legend("bottomright",paste0("(",auclist,") ",f2name),col=1:5,lty=1,bty="n")
      dev.off()
      
    }
  }
}



