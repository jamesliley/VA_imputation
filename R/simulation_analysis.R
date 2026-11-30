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
library(fANCOVA)

# Some data
load("RData/raw_data_openVA.RData")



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
lname=c(TeX("$\\hat{I}(\\cdot)$",italic=TRUE),
        TeX("$\\hat{N}(\\cdot)$",italic=TRUE),
        TeX("$\\hat{C}(\\cdot)$",italic=TRUE),
        TeX("$\\hat{R}_2(\\cdot)$",italic=TRUE),
        TeX("$\\hat{R}_3(\\cdot)$",italic=TRUE),
        "Lik.")


##**********************************************************************
##  General comparison against perturbed probbase                   ####
##**********************************************************************

# Pertubation simulations ####
resp=list()
lxp=list.files(d_data,pattern="pert*",full.names=TRUE)
nx=c()
ind=1
for (i in 1:length(lxp)) {
  tryCatch({load(lxp[i])
    resp[[ind]]=output_list
    nx[ind]=basename(lxp[i])
    ind=ind+1
  },error=function(e) {}, finally={})
}
# Fix EM
names(resp)=nx


# Summary table
id=names(resp)
seed=unlist(lapply(resp,function(x) x$seed))
nsim=unlist(lapply(resp,function(x) x$nsim))
ntrial=unlist(lapply(resp,function(x) dim(x$rec_tab[[1]])[1]))
ndv=unlist(lapply(resp,function(x) length(x$dv)))
vtype=unlist(lapply(resp,function(x) x$va_mode))
atype=unlist(lapply(resp,function(x) if ("ci_asm" %in% names(x)) x$ci_asm else 1))
ptab=data.frame(id,seed,nsim,ntrial,ndv,vtype,atype)
rownames(ptab)=NULL
uv=unique(c(ptab$vtype))

# With real probbase and calibrated VA algorithm
ie_real=unlist(lapply(resp,function(x) x$s_real[1]))
v_real=unlist(lapply(resp,function(x) x$s_real[2]))
c_real=unlist(lapply(resp,function(x) x$s_real[3]))
a2_real=unlist(lapply(resp,function(x) x$s_real[4]))
a3_real=unlist(lapply(resp,function(x) x$s_real[5]))
em_real=unlist(lapply(resp,function(x) x$s_real[6]))
ptab=cbind(ptab,ie_real,v_real,c_real,a2_real,a3_real,em_real)

# Quantile amongst perturbed samples
iname=names(resp[[1]]$rec_tab)
jname=c("ie","v","c","a2","a3","em")
for (ii in 1:3) {
  suff=iname[ii]
  dt=c()
  for (jj in 1:length(lname)) {
    x=unlist(lapply(resp,function(x) ecdf(x$rec_tab[[ii]][,jj])(x$s_real[jj])))
    dt=cbind(dt,x)
  }
  colnames(dt)=paste0(jname,"_",suff)
  ptab=cbind(ptab,dt)
}

# Fix EM
g=grep("em",colnames(ptab)) 
g=setdiff(g,"em_real")
ptab[,g]=1-ptab[,g]
ptab[,"em_real"]=-ptab[,"em_real"]



# Plot summaries
alpha=0.95 # confidence envelope width
if (!file.exists(paste0(d_save,"quantiles/"))) dir.create(paste0(d_save,"quantiles/"))
if (!file.exists(paste0(d_save,"quantiles/individual/"))) dir.create(paste0(d_save,"quantiles/individual/"))
if (!file.exists(paste0(d_save,"quantiles/combined"))) dir.create(paste0(d_save,"quantiles/combined/"))
fname=c("Imputation error","Viability","Coherence","Two-way agreement","Three-way agreement","Expectation-Maximisation")
gname=c("random probbase","all perturbed","20 perturbed")
lsum=list()
for (a in 0:1) {
  lsumx=list()
  for (u in 1:length(uv)) {
    w=which(ptab$vtype==uv[u] & ptab$atype==a & ptab$ntrial>35)
    lsumuv=list()
    for (m in 1:length(lname)) {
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
        lxx=loess.as(x,y,criterion="aicc"); 
        plx=predict(lxx,se=T) 
        qv=qt(1-(alpha/2),plx$df); 
        lx=lxx$fit; qse=plx$se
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
  for (u in 1:length(uv)) {
    for (a in 0:1) {
      sname=paste0(uv[u],"_combined_",iname[i],"_asm",a)
      pdf(paste0(d_save,"quantiles/combined/",sname,".pdf"))
      
      plot(0,type="n",xlim=c(0,max(ptab$nsim)),ylim=c(0,1),
           xlab="Number of VA interviews",
           ylab="Quantile amongst perturbed samples",
           main=paste0("Quantiles amongst samples; ", gname[i],"; ",uv[u]))
      
      for (m in 1:length(lname)) {
        sub=lsum[[1+a]][[u]][[m]][[i]]
        polygon(sub$xp,sub$yp,col=m,border=NA)
        lines(sub$x,sub$lx,col=m,lwd=3)
      }
      legend("topright",lname,col=1:length(lname),lty=1,lwd=3)
      dev.off()
    }
  }
}

##**********************************************************************
##  Pertubation - dressed figures for manuscript                    ####
##**********************************************************************

# Show with and without assumption
sname=paste0("exactVA_combined_perturbed_asm01")

if (!file.exists(paste0(d_save,"manuscript/"))) dir.create(paste0(d_save,"manuscript/"))

# Store data to make combined plot later
sublist=list()
for (a in 0:1) {
  sub0=list()
  for (m in 1:(length(lname)-1)) {
    sub=lsum[[1+a]][[1]][[m]][[3]]
    sub0[[m]]=sub
  }
  sublist[[1+a]]=sub0
}

cplotlist=list()
cplotlist[[1]]=list(
  xmax=max(ptab$nsim),
  sublist=sublist,
  sub=lsum[[2]][[1]][[6]][[3]],
  lname=lname
)

pdf(paste0(d_save,"manuscript/",sname,".pdf"),width=7,height=6)

plot(0,type="n",xlim=c(0,cplotlist[[1]]$xmax),ylim=c(0,0.55),
     xlab="Number of VA interviews (n)",
     ylab="Quantile amongst perturbed probbases",
     main="")

for (a in 0:1) {
  for (m in 1:(length(lname)-1)) {
    sub=cplotlist[[1]]$sublist[[1+a]][[m]]
    polygon(sub$xp,sub$yp,col=m,border=NA)
    lines(sub$x,pmax(sub$lx,0),col=m,lwd=1,lty=2-a)
  }
}
sub=cplotlist[[1]]$sub
polygon(sub$xp,sub$yp,col=6,border=NA)
lines(sub$x,pmax(sub$lx,0),col=6,lwd=1,lty=1)
legend("bottomleft",cplotlist[[1]]$lname,col=1:length(cplotlist[[1]]$lname),lty=1,lwd=1,bty="n")
dev.off()


# Figures for supplement

uv=c("exactVA","interVA")
pname=c("All perturbed", "Part perturbed")

for (u in 1:length(uv)) {
  vt=uv[u]
  for (ix in 2:3) {
    sname=paste0("supp_pertubation_",vt,"_combined_",iname[ix],"_asm01")
    pdf(paste0(d_save,"manuscript/",sname,".pdf"),width=7,height=6)
    
    if (ix==2) {
      yrange=c(0,0.2)
      lpos="topright"
    }
    if (ix==3) {
      yrange=c(0,0.55)
      lpos="bottomleft"
    }
    
    plot(0,type="n",xlim=c(0,max(ptab$nsim)),ylim=yrange,
         xlab="Number of VA interviews (n)",
         ylab="Quantile amongst perturbed probbases",
         main=paste0("VA method: ",vt,"; ",pname[ix-1]))
    
    for (a in 0:1) {
      for (m in 1:(length(lname)-1)) {
        sub=lsum[[1+a]][[u]][[m]][[ix]]
        polygon(sub$xp,sub$yp,col=m,border=NA)
        lines(sub$x,pmax(sub$lx,0),col=m,lwd=1,lty=2-a)
      }
    }
    if (u==1) {
      sub=lsum[[2]][[1]][[6]][[ix]]
      polygon(sub$xp,sub$yp,col=6,border=NA)
      lines(sub$x,sub$lx,col=6,lwd=1,lty=1)
      lnamex=lname
    } else lnamex=lname[1:(length(lname)-1)]
    
    
    legend(lpos,lnamex,col=1:length(lnamex),lty=1,lwd=1,bty="n")
    
    dev.off()
  }
}



## Clean up for memory
rm(list=c("resp","lsum"))
gc()


##**********************************************************************
##  Reconstruction                                                  ####
##**********************************************************************

# Reconstruction simulations ####
lxr=list.files(d_data,pattern="rec*",full.names=TRUE)
nx=c()
resr=list()
ind=1
for (i in 1:length(lxr)) {
  tryCatch({load(lxr[i])
    resr[[ind]]=output_list
    nx[ind]=basename(lxr[i])
    ind=ind+1
  },error=function(e) {}, finally={})
}
names(resr)=nx




jname=c("ie","v","c","a2","a3","em")
kname=c("imputation_error","viability","coherence","a2","a3","em")
fname=c("Imputation error","Viability","Coherence","Two-way agreement","Three-way agreement","Expectation-maximisation")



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
fname=c("Imputation error","Viability","Coherence","Two-way agreement","Three-way agreement","Expectation-Maximisation")
alpha = 5e-2
for (a in 0:1) {
  for (u in 1:length(uv)) {
    w=which(rtab$vtype==uv[u] & rtab$atype==a)
    for (m in 1:length(lname)) {
      sname=paste0("error_",uv[u],"_",jname[m],"_asm",a)
      pdf(paste0(d_save,"reconstruction/individual/",sname,".pdf"))
      xname=paste0("d_",jname[m])
      plot(0,type="n",xlim=c(0,max(rtab$nsim)),ylim=c(0,1/2),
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
        if (length(sub)>20) {
          xs=x[sub]; ys=y[sub]; 
          ox=order(xs); xs=xs[ox]; ys=ys[ox]
          points(xs,ys,col=1+ii,pch=16,cex=0.5)
          
          # Add LOESS fit and confidence bands
          lxs=loess.as(xs,ys,criterion="aicc");
          plxs=predict(lxs,se=T)
          lxsf=lxs$fitted; 
          qv=qt(1-(alpha/2),plxs$df); qse=plxs$se
          xp=c(xs,rev(xs)); yp=c(lxsf+qv*qse,rev(lxsf-qv*qse))
          polygon(xp,yp,col=1+ii,border=NA)
          lines(xs,pmax(lxsf,0),col=1+ii,lwd=3)
          
        }
        
        #lines(xs[ox],lxs$fitted[ox],col=1+ii,lwd=3)
      }
      legend("topright",c("2:5","6:10","11:15","16:20"),col=1+(1:length(subr)),lty=1,lwd=3)
      dev.off()
    }
    
    sname_combined=paste0("error_",uv[u],"_combined","_asm",a)
    pdf(paste0(d_save,"reconstruction/combined/",sname_combined,".pdf"))
    plot(0,type="n",xlim=c(0,max(rtab$nsim)),ylim=c(0,1/2),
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
      lxs=loess.as(xs,ys,criterion="aicc");
      plxs=predict(lxs,se=T)
      lxsf=lxs$fitted; 
      qv=qt(1-(alpha/2),plxs$df); qse=plxs$se
      xp=c(xs,rev(xs)); yp=c(lxsf+qv*qse,rev(lxsf-qv*qse))
      polygon(xp,yp,col=j,border=NA)
      lines(xs,pmax(lxsf,0),col=j,lwd=3)
    }
    legend("topright",lname,col=1:length(lname),lty=1,lwd=3)
    dev.off()
  }
}


##**********************************************************************
##  Reconstruction - dressed figures for manuscript                 ####
##**********************************************************************

# Show with and without assumption
sname=paste0("exactVA_combined_reconstruction_asm01")

# Store data to make combined plot later
sublist=list()
for (a in 0:1) {
  sub0=list()
  w=which(rtab$vtype=="exactVA" & rtab$atype==a)
  for (j in 1:length(jname)) {
    xname=paste0("d_",jname[j])
    x=rtab$nsim[w]
    y=rtab[w,xname]
    sub0[[j]]=list(x=x,y=y)
  }
  sublist[[a+1]]=sub0
}

cplotlist[[2]]=list(
  xmax=max(rtab$nsim),
  alpha=alpha,
  sublist=sublist,
  lname=lname
)

pdf(paste0(d_save,"manuscript/",sname,".pdf"),width=7,height=6)

plot(0,type="n",xlim=c(0,cplotlist[[2]]$xmax),ylim=c(0,1/2),
     xlab="Number of VA interviews",
     ylab="Error on reconstruction",
     main="")

for (a in 0:1) {
  #    w=which(rtab$vtype=="exactVA" & rtab$atype==a)
  for (j in 1:length(jname)) {
    #      xname=paste0("d_",jname[j])
    x=cplotlist[[2]]$sublist[[1+a]][[j]]$x
    y=cplotlist[[2]]$sublist[[1+a]][[j]]$y
    
    ww=which(is.finite(y)); x=x[ww]; y=y[ww]; 
    
    ox=order(x); xs=x[ox]; ys=y[ox]
    
    # Add LOESS fit and confidence bands
    lxs=loess.as(xs,ys,criterion="aicc"); 
    plxs=predict(lxs,se=T)
    lxsf=lxs$fitted; 
    qv=qt(1-(alpha/2),plxs$df); qse=plxs$se
    #xp=c(xs,rev(xs)); yp=c(lxsf+qv*qse,rev(lxsf-qv*qse))
    #polygon(xp,yp,col=j,border=NA)
    lines(xs,pmax(lxsf,0),col=j,lwd=1,lty=2-a)
  }
}
legend("topright",cplotlist[[2]]$lname,col=1:length(cplotlist[[2]]$lname),lty=1,lwd=3,bty="n",ncol=2)
dev.off()



# Figures for supplement
uv=c("exactVA","interVA")
for (u in 1:length(uv)) {
  vt=uv[u]
  sname=paste0("supp_reconstruction_",vt,"_combined_asm01")
  pdf(paste0(d_save,"manuscript/",sname,".pdf"),width=7,height=6)
  
  plot(0,type="n",xlim=c(0,max(rtab$nsim)),ylim=c(0,1/2),
       xlab="Number of VA interviews",
       ylab="Error on reconstruction",
       main=paste0("VA type: ",vt))
  
  for (a in 0:1) {
    w=which(rtab$vtype=="exactVA" & rtab$atype==a )
    
    if (a==1 & vt=="exactVA") nmax=6 else nmax=5
    for (j in 1:nmax) {
      xname=paste0("d_",jname[j])
      x=rtab$nsim[w]
      y=rtab[w,xname]
      ww=which(is.finite(y)); x=x[ww]; y=y[ww]; 
      
      ox=order(x); xs=x[ox]; ys=y[ox]
      
      # Add LOESS fit and confidence bands
      lxs=loess.as(xs,ys,criterion="aicc");; 
      plxs=predict(lxs,se=T)
      lxsf=lxs$fitted; 
      qv=qt(1-(alpha/2),plxs$df); qse=plxs$se
      #xp=c(xs,rev(xs)); yp=c(lxsf+qv*qse,rev(lxsf-qv*qse))
      #polygon(xp,yp,col=j,border=NA)
      lines(xs,lxsf,col=j,lwd=1,lty=2-a)
    }
  }
  legend("topright",lname[1:nmax],col=1:nmax,lty=1,lwd=3,bty="n",ncol=2)
  dev.off()
}



## Clean up for memory
rm(list=c("resr"))
gc()



##**********************************************************************
##  Search                                                          ####
##**********************************************************************


# Search simulations ####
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


# Auxiliary function to make legend labels
clab = function(lname, val) {
  as.expression(lapply(1:length(lname), function(i) {
    bquote(.(lname[[i]]) : .(val[i]))})  
  )
}


# Summary table
id=nx
seed=unlist(lapply(ress,function(x) x$seed))
nsim=unlist(lapply(ress,function(x) x$nsim))
ndv=unlist(lapply(ress,function(x) x$dv))
np=unlist(lapply(ress,function(x) length(x$perturbed)))
plev=unlist(lapply(ress,function(x) x$pertubation_level))
vtype=unlist(lapply(ress,function(x) x$va_mode))
jname=c("ie","v","c","a2","a3","em")
xtype=unlist(lapply(ress,function(x) x$w_rec))
atype=unlist(lapply(ress,function(x) if ("ci_asm" %in% names(x)) x$ci_asm else 1))
stab=data.frame(id,seed,nsim,ndv,np,plev,vtype,xtype,atype)
rownames(stab)=NULL

# Function to extract prediction and target from stab, ress
# w: indices to extract
extract=function(w) {
  nmax=sum(unlist(lapply(ress[w],function(x) length(which(x$fd_mat[[x$w_rec]] > -0.5)))))
  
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
  index=rep(0,nmax)
  ind=1
  for (i in 1:length(w)) {
    x=ress[[w[i]]]
    xx=x$w_rec
    ww=which(x$fd_mat[[xx]] > -0.5)
    nn=length(ww)
    if (nn>2) {
      sub=ind:(ind+nn-1)
      seed[sub]=rep(x$seed,nn)
      nsim[sub]=rep(x$nsim,nn)
      va_mode[sub]=rep(x$va_mode,nn)
      xtype[sub]=rep(x$w_rec,nn)
      atype[sub]=rep(stab$atype[w[i]],nn)
      epsilon[sub]=rep(x$epsilon,nn)
      pbp[sub]=x$probbase_perturbed[ww]
      pbt[sub]=x$probbase[ww]
      yfd[sub]=x$fd_mat[[xx]][ww]
      yfit[sub]=x$fit_mat[[xx]][ww]
      index[sub]=1:nn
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
                 index=index,
                 yfit=yfit)
  
  return(rec)
}

# Plots
f2name=lname
uv=c("exactVA","interVA")
if (!file.exists(paste0(d_save,"search/"))) dir.create(paste0(d_save,"search/"))
if (!file.exists(paste0(d_save,"search/"))) dir.create(paste0(d_save,"search/"))

rocsavename=paste0("RData/roc_save_",length(ress),".RData")

resave=FALSE
if (!file.exists(rocsavename)) {
  roclist_fit=list()
  roclist_fd=list()
  ind_fit=1
  ind_fd=1
  resave=TRUE
} else load(rocsavename)

# Use these percentage thresholds
trange= c(5,10,20)

imax=2*length(trange)*2*length(lname)

ind_track=1
for (a in 0:1) {
  for (xxt in trange) {
    if (!file.exists(paste0(d_save,"search/t",xxt))) dir.create(paste0(d_save,"search/t",xxt))
    thresh=xxt/100
    t1=0.25-thresh
    
    for (vt in uv) {
      sname1=paste0(d_save,"search/t",xxt,"/roc_",vt,"_thr",xxt,"_asm",a,"_fit.pdf")
      
      pdf(sname1,width=5,height=5)
      auclist=rep(0,5)
      for (j in 1:length(lname)) {  
        
        rocname=paste0(vt,"_",j,"_",a)
        if (resave) {
          w1=which(stab$vtype==vt & stab$xtype==j & stab$atype==a)
          rec=extract(w1)
          
          x=(rec$pbp-rec$pbt)
          xt=(abs(x)>thresh)
          y=rec$yfit
          y2=rec$pbp-y
          
          # Subsample to correct success proportion
          wx1=which(xt==1); wx0=which(xt==0)
          if (length(wx1)/length(wx0) < t1/(1-t1)) {
            wx0=sample(wx0,round(length(wx1)*(1-t1)/t1))
          } else {
            wx1=sample(wx1,round(length(wx0)*t1/(1-t1)))
          }
          wx=c(wx0,wx1)
          xt=xt[wx]; y2=y2[wx]
          # print(mean(xt))
          
          
          g=suppressWarnings(getroc(xt,abs(y2)))
          
          # Save
          roclist_fit[[ind_fit]]=g
          names(roclist_fit)[ind_fit]=rocname
          ind_fit=ind_fit+1
          rm(list="rec")
          
        } else g=roclist_fit[[rocname]]
        
        auclist[j]=signif(g$auc,digits=2)
        if (j==1) plot(g,col="black") else lines(1-g$spec,g$sens,col=j)
        
      }
      legend("bottomright",clab(lname,auclist),col=1:length(lname),lty=1,bty="n")
      dev.off()
      
      sname2=paste0(d_save,"search/t",xxt,"/roc_",vt,"_thr",xxt,"_asm",a,"_fd.pdf")
      
      pdf(sname2,width=5,height=5)
      auclist=rep(0,5)
      for (j in 1:length(lname)) {  
        rocname=paste0(vt,"_",j,"_",a)
        
        if (resave) {
          
          w1=which(stab$vtype==vt & stab$xtype==j & stab$atype==a)
          rec=extract(w1)
          
          x=(rec$pbp-rec$pbt)
          xt=(abs(x)>thresh)
          y=rec$yfit
          y2=rec$pbp-y
          
          # Subsample to correct success proportion
          wx1=which(xt==1); wx0=which(xt==0)
          if (length(wx1)/length(wx0) < t1/(1-t1)) {
            wx0=sample(wx0,round(length(wx1)*(1-t1)/t1))
          } else {
            wx1=sample(wx1,round(length(wx0)*t1/(1-t1)))
          }
          wx=c(wx0,wx1)
          xt=xt[wx]; y2=y2[wx]
          # print(mean(xt))
          
          
          g=suppressWarnings(getroc(xt,y2))
          
          roclist_fd[[ind_fd]]=g
          names(roclist_fd)[ind_fd]=rocname
          ind_fd=ind_fd+1
          rm(list="rec")
          gc()
          
        } else g=roclist_fd[[rocname]]
        
        auclist[j]=signif(g$auc,digits=2)
        if (j==1) plot(g,col="black") else lines(1-g$spec,g$sens,col=j)
        
      }
      legend("bottomright",clab(lname,auclist),col=1:length(lname),lty=1,bty="n")
      dev.off()
      
      if ((ind_track %% 5)==0) print(paste0(ind_track," of ",imax))
      
    }
  }
}

if (resave) save(roclist_fit,roclist_fd,file=rocsavename)


##**********************************************************************
##  Search - dressed figures for manuscript                         ####
##**********************************************************************


# Show with and without assumption
sname=paste0("exactVA_combined_roc_asm01")


# Store data to make combined plot later
sublist=list()
for (a in 0:1) {
  thresh=0.05
  t1=0.2 # Proportion of 1's
  auclist=rep(0,length(lname))
  sub0=list()
  for (j in 1:length(lname)) {  
    rname=paste0("exactVA_",j,"_",a)
    
    g=roclist_fit[[rname]]
    sub0[[j]]=g
    auclist[j]=signif(g$auc,digits=2)
  }
  sub0$auclist=auclist
  sublist[[1+a]]=sub0
}

cplotlist[[3]]=list(
  thresh=0.05,
  t1=0.2,
  alpha=alpha,
  sublist=sublist,
  lname=lname
)





pdf(paste0(d_save,"manuscript/",sname,".pdf"),width=7,height=6)

plot(0,xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i",
     xlab="1 - Spec. ",ylab="Sens.",type="n")
abline(0,1,lty=3)

for (a in 0:1) {
  thresh=cplotlist[[3]]$thresh
  t1=cplotlist[[3]]$t1 # Proportion of 1's
  auclist=cplotlist[[3]]$sublist$auclist
  for (j in 1:length(cplotlist[[3]]$lname)) {  
    g=cplotlist[[3]]$sublist[[1+a]][[j]]
    
    if (!(j==6 & a==0)) lines(1-g$spec,g$sens,col=j,lty=2-a,lwd=1)
  }
}
legend("bottomright",clab(cplotlist[[3]]$lname,cplotlist[[3]]$sublist[[2]]$auclist),col=1:length(lname),lty=1,bty="n")

dev.off()


# Figures for supplement
uv=c("exactVA","interVA")
for (u in uv) {
  sname=paste0("supp_search_",u,"_combined_asm01")
  pdf(paste0(d_save,"manuscript/",sname,".pdf"),width=7,height=6)
  
  plot(0,xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i",
       xlab="1 - Spec. ",ylab="Sens.",type="n",main=paste0("VA method: ",u))
  abline(0,1,lty=3)
  
  for (a in 0:1) {
    thresh=0.05
    t1=0.2 # Proportion of 1's
    auclist=rep(0,length(lname))
    if (u=="exactVA") lmax=6 else lmax=5
    for (j in 1:lmax) {  
      rname=paste0(u,"_",j,"_",a)
      
      g=roclist_fit[[rname]]
      auclist[j]=signif(g$auc,digits=2)
      if (!(j==6 & a==0)) lines(1-g$spec,g$sens,col=j,lty=2-a,lwd=1)
    }
  }
  legend("bottomright",clab(lname,auclist)[1:lmax],col=1:lmax,lty=1,bty="n")
  
  dev.off()
}



## Clean up for memory
rm(list=c("ress"))
gc()



##**********************************************************************
##  Combined figure for manuscript                                  ####
##**********************************************************************

pdf(paste0(d_save,"manuscript/main_combined.pdf"),width=9,height=2.5)
par(mfrow=c(1,4),mar=c(5,5,1,1))

# Pertubation
plot(0,type="n",xlim=c(0,cplotlist[[1]]$xmax),ylim=c(0,0.55),
     xlab="Number of samples (n)",
     ylab="Quantile amongst \n perturbed probbases",
     main="")

for (a in 0:1) {
  for (m in 1:(length(lname)-1)) {
    sub=cplotlist[[1]]$sublist[[1+a]][[m]]
    polygon(sub$xp,sub$yp,col=m,border=NA)
    lines(sub$x,pmax(sub$lx,0),col=m,lwd=1,lty=2-a)
  }
}
sub=cplotlist[[1]]$sub
polygon(sub$xp,sub$yp,col=6,border=NA)
lines(sub$x,pmax(sub$lx,0),col=6,lwd=1,lty=1)
#legend("bottomleft",cplotlist[[1]]$lname,col=1:length(cplotlist[[1]]$lname),lty=1,lwd=1,bty="n")




# Reconstruction
plot(0,type="n",xlim=c(0,cplotlist[[2]]$xmax),ylim=c(0,1/2),
     xlab="Number of samples (n)",
     ylab="Mean squared error \n over reconstructed entries",
     main="")

for (a in 0:1) {
  #    w=which(rtab$vtype=="exactVA" & rtab$atype==a)
  for (j in 1:length(jname)) {
    #      xname=paste0("d_",jname[j])
    x=cplotlist[[2]]$sublist[[1+a]][[j]]$x
    y=cplotlist[[2]]$sublist[[1+a]][[j]]$y
    
    ww=which(is.finite(y)); x=x[ww]; y=y[ww]; 
    
    ox=order(x); xs=x[ox]; ys=y[ox]
    
    # Add LOESS fit and confidence bands
    lxs=loess.as(xs,ys,criterion="aicc"); 
    plxs=predict(lxs,se=T)
    lxsf=lxs$fitted; 
    qv=qt(1-(alpha/2),plxs$df); qse=plxs$se
    #xp=c(xs,rev(xs)); yp=c(lxsf+qv*qse,rev(lxsf-qv*qse))
    #polygon(xp,yp,col=j,border=NA)
    lines(xs,pmax(lxsf,0),col=j,lwd=1,lty=2-a)
  }
}
#legend("topright",cplotlist[[2]]$lname,col=1:length(cplotlist[[2]]$lname),lty=1,lwd=3,bty="n",ncol=2)




# Search

plot(0,xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i",
     xlab="1 - Specificity ",ylab="Sensitivity",type="n")
abline(0,1,lty=3)

for (a in 0:1) {
  thresh=cplotlist[[3]]$thresh
  t1=cplotlist[[3]]$t1 # Proportion of 1's
  auclist=cplotlist[[3]]$sublist$auclist
  for (j in 1:length(cplotlist[[3]]$lname)) {  
    g=cplotlist[[3]]$sublist[[1+a]][[j]]
    
    if (!(j==6 & a==0)) lines(1-g$spec,g$sens,col=j,lty=2-a,lwd=1)
  }
}

par(mar=c(1,1,1,1))
plot(0,xlim=c(0,1),ylim=c(0,1),bty="n",ann=F,xaxt="n",yaxt="n",type="n")

sl=seq(0.8,0.2,length=6)
w=0.13; g=0.1; x1=0; x2=x1 + w + g; vg=0.03
segments(x1,sl[1:5],x1+w,sl[1:5],col=1:5,lty=1)
segments(x2,sl[1:5],x2+w,sl[1:5],col=1:5,lty=2)
segments(x1 + (2*w + g)/2 - w/2,sl[6],
         x1 + (2*w + g)/2 + w/2,sl[6],col=6,lty=1)
segments(x1 + w + g,sl[1:5] + vg,x1 + w ,sl[1:5]-vg)



atext=paste0(cplotlist[[3]]$sublist[[2]]$auclist,"/",
             cplotlist[[3]]$sublist[[1]]$auclist)
atext[6]=cplotlist[[3]]$sublist[[2]]$auclist[6]

xtext=clab(cplotlist[[2]]$lname,atext)

text(x2 + w + 3*g,sl,xtext)

#legend(0,0.5,clab(cplotlist[[3]]$lname,cplotlist[[3]]$sublist[[2]]$auclist),col=1:length(lname),lty=1,bty="n")

dev.off()


##**********************************************************************
##  Other plots                                                     ####
##**********************************************************************


## Inter-question covariance matrices with and without assumption 1
tx0=realisticVA(10000,seed=12345,raw_data$probbase,raw_data$RandomPhysician,ci_asm=0) 
tx1=realisticVA(10000,seed=12345,raw_data$probbase,raw_data$RandomPhysician,ci_asm=1) 

for (a in 0:1) {
  
  j=1 # plot this CoD
  
  pdf(paste0("results/manuscript/cor_example_",a,".pdf"))
  if (a==0) tx=tx0 else tx=tx1
  
  ox1=order(tx$blocks)
  s_q=dim(tx$probbase)[1]
  image(1:s_q,1:s_q,
        tx$fcov[[j]][ox1,ox1],
        col=colorRampPalette(c("blue","white","red"))(101),
        zlim=c(-1,1),
        xlab="Questions, ordered by block",ylab="")
  nb=as.vector(table(tx1$blocks))
  abline(h=cumsum(nb),v=cumsum(nb),lty=2)
  
  # Crude legend
  x=10; y=80; h=40; w=10; r=50
  polygon(c(x-w/2,x-w/2,x+ 2.5*w, x+2.5*w),c(y-w,y+h+w,y+h+w,y-w),
          col="white",border=NA)
  image(seq(x,x+w,length=r),
        seq(y,y+h,length=r),
        outer(rep(1,r),seq(-1,1,length=r)),
        col=colorRampPalette(c("blue","white","red"))(101),
        add=T)
  text(x + 1.5*w,y,"-1")
  text(x + 1.5*w,y+ h/2,"0")
  text(x + 1.5*w,y+ h,"1")
  
  dev.off()
  
}

