##**********************************************************************
##  Calibration of marginal probabilities in verbal autopsy         ####
##   Test of imputation proposal
##  Nathan Higgins, James Liley, Eilidh Cowan                                                         
##  2025                                                              
##**********************************************************************


##**********************************************************************
##  Functions, packages, scripts, data                              ####
##**********************************************************************


# Packages
# library(openVA)           # Standard VA suite
# library(nbc4va)           # Naive Bayes VA
library(mnormt)           # Multivariate normal distribution
# library(SPARRAfairness)   # ROC curves
# library(latex2exp)        # Plotting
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
##  Read in openVA data                                             ####
##**********************************************************************

# Due to problems with rJava in HPC environment, necessary datasets from
#  the openVA package were saved offline. We generated the object
#  cod_subcategories manually. 
#
# library(openVA)
# library(nbc4va)
#
# data(RandomPhysician)
# data(probbase)
# data(RandomVA1)
# 
# raw_data=list(probbase=probbase,
#               RandomPhysician=RandomPhysician,
#               RandomVA1=RandomVA1,
#               cod_subcategories=cod_subcategories)
#
# save(raw_data,file="raw_data_openVA.RData")
#


# Read in data
load("RData/raw_data_openVA.RData")

print("Started")




##**********************************************************************
##  Switches and settings                                           ####
##**********************************************************************

# Command arguments
args = commandArgs(trailingOnly = TRUE)
ci_asm=NULL
va_mode_index=NULL
w_rec=NULL
nsim=NULL
if (length(args)>0) {
  ci_asm=as.numeric(args[1])
}
if (length(args)>1) {
  va_mode_index=as.numeric(args[1])
}
if (length(args)>2) {
  w_rec=as.numeric(args[2])
}
if (length(args)>3) {
  nsim=as.numeric(args[3])
}

# Random seed
seed=as.numeric(Sys.time()) + sample(10000000,1)
set.seed(seed)
print(paste0("Seed: ",seed))

# Reproducibility
rversion=R.Version()
sessioninfo=sessionInfo()

# Number of simulations
simr=500:15000
if (is.null(nsim)) nsim=sample(simr,1,prob=(simr)^(-1/2)) # more simulations mean more accurate probbase reconstruction
plim=1e-3 # minimum probbase value

# Realistic or simple distribution of (A,D)
realistic=TRUE

# Use interVA or exact VA
if (is.null(va_mode_index)) va_mode_index=sample(2,1)
va_mode=c("interVA","exactVA")[va_mode_index]

# Conditional independence assumption satisfied
if (is.null(ci_asm)) ci_asm=sample(0:1,1)

# File name to save data
fname=paste0("images/rec_",gsub(" ","_",seed,".RData"))

# Print	status
print(paste0("CI assumption: ",ci_asm))
print(paste0("Realistic simulation: ",realistic))
print(paste0("VA type: ",va_mode))
print(paste0("Number of simulations: ",nsim))
print(paste0("Save file: ",fname))


print("Switches set")




##**********************************************************************
##  Define CoD/answer distribution                                  ####
##**********************************************************************

if (realistic) { # Learn parameters for simulation from real data
  tx=realisticVA(nsim,seed=NULL,raw_data$probbase,raw_data$RandomPhysician,ci_asm=ci_asm) 
  
  prior=tx$prior
  probbase=tx$probbase
  blocks=tx$blocks
  sblocks=tx$sblocks
  va=tx$va
  clist0=tx$clist
}


if (!realistic) { # Simple test case
  n=7; s=9; nb=3; r=3
  tx=testva(r,s,nsim,nb,seed=seed)
  
  prior=tx$prior
  probbase=tx$probbase
  blocks=tx$blocks
  sblocks=tx$blocks
  va=tx$va
  clist0=tx$clist
}


## Now:
# probbase: a s x r matrix; probbase[k,j]=P(A_k=1|D=j)
# prior: a length-r vector; prior[j]=P(D=j)
# blocks: a length-s vector with blocks[k]=block of question k
# sblocks: a length-s vector with sub-blocks of small enough size to work with MVN
# clist: a list of length r containing lists of sub-blocks which give covariance matrices. 





##**********************************************************************
##  VA algorithm                                                    ####
##**********************************************************************

if (va_mode=="interVA") {
  VV=interVA
  va_parameters=list()
} 

if (va_mode=="exactVA") {
  VV=v_exact
  va_parameters=list(clist=clist0,sblocks=sblocks,exact=FALSE)
}





##**********************************************************************
##  Perturb some elements and try and recover them                  ####
##**********************************************************************

w=which(probbase>0.05 & probbase<0.95)
ndv=sample(2:20,1)
dv=sample(w,ndv)
p_true=probbase[dv]

ox_imputation_error=NULL
ox_viability=NULL
ox_coherence=NULL
ox_a2=NULL
ox_a3=NULL


# Do only one reconstruction; otherwise	takes too long.
if (is.null(w_rec)) w_rec=sample(5,1)


output_list=list(
  seed=seed,
  sessioninfo=sessioninfo,
  rversion=rversion,
  nsim=nsim,
  dv=dv,
  w_rec=w_rec,
  p_true=p_true,
  va_mode=va_mode,
  ci_asm=ci_asm,
  ox_imputation_error=ox_imputation_error,
  ox_viability=ox_viability,
  ox_coherence=ox_coherence,
  ox_a2=ox_a2,
  ox_a3=ox_a3)
save(output_list,file=fname)






if (w_rec==1) {
  
  ## Test imputation error
  f_imputation_error=function(v) {
    vx=pmax(pmin(v,1- plim),plim)
    probbase2=probbase
    probbase2[dv]=vx
    out=va_imputation_error(va,probbase2,prior,VV,blocks,parameters=va_parameters)
    return(out)
  }
  ox_imputation_error=optim(runif(ndv),
                            f_imputation_error,
                            lower=rep(plim,ndv),
                            upper=rep(1-plim,ndv),
                            control=list(trace=6))
  
}




if (w_rec==2) {
  
  ## Test viability
  
  ## Precompute
  s=dim(probbase)[1]; n=dim(va)[1]; n_b=max(blocks)
  unq=apply(va+1,1,function(x) paste0(x,collapse="")) # VA summaries; could convert to ternary
  vaf=as.character(factor(unq,levels=unique(unq))) # label common answers together
  tv=table(vaf)
  vf=tv[vaf]; vf[which(is.na(vf))]=0; vf=vf/n
  
  f_viability=function(v) {
    vx=pmax(pmin(v,1- plim),plim)
    probbase2=probbase
    probbase2[dv]=vx
    out=(10^6)*va_viability(va,probbase2,prior,VV,vf=vf,parameters=va_parameters)
    return(out)
  }
  ox_viability=optim(runif(ndv),
                     f_viability,
                     lower=rep(plim,ndv),
                     upper=rep(1-plim,ndv),
                     control=list(trace=6))
  
}


if (w_rec==3) {
  
  ## Test coherence
  
  ## Precompute
  s=dim(probbase)[1]; n=dim(va)[1]; n_b=max(blocks)
  unq=apply(va+1,1,function(x) paste0(x,collapse="")) # VA hashing; usually not that many questionnaires
  vaf=as.character(factor(unq,levels=unique(unq))) # label common answers together
  tv=table(vaf)
  vf=tv[vaf]; vf[which(is.na(vf))]=0; vf=vf/n

  vfa=rep(1,length(vf))
  for (b in 1:n_b) {
    wb=which(blocks==b)
    unqb=apply(va[,wb,drop=FALSE]+1,1,function(x) paste0(x,collapse="")) # Hash block
    vafb=as.character(factor(unqb,levels=unique(unqb))) # label common answers together
    tvb=table(vafb)
    vfb=tvb[vafb]; vfb[which(is.na(vfb))]=0; vfb=vfb/n
    vfa=vfa*vfb
  }
  
  
  f_coherence=function(v) {
    vx=pmax(pmin(v,1- plim),plim)
    probbase2=probbase
    probbase2[dv]=vx
    out=(10^8)*va_coherence(va,prior,blocks,V=VV,Vmat=NULL,probbase2,prior,vf=vf,vfa=vfa,parameters=va_parameters)
    return(out)
  }
  ox_coherence=optim(runif(ndv),
                     f_coherence,
                     lower=rep(plim,ndv),
                     upper=rep(1-plim,ndv),
                     control=list(trace=6))
  
  
}

if (w_rec==4) {
  
  ## Test 2-way agreement. Faster to precompute
  s=dim(probbase)[1]; n=dim(va)[1]
  A11=matrix(0,s,s)
  for (k in 1:s) A11[k,]=colSums((va==1)*(va[,k]==1))
  A11=A11/n
  
  f_a2=function(v) {
    vx=pmax(pmin(v,1- plim),plim)
    probbase2=probbase
    probbase2[dv]=vx
    out=va_agreement2(va,prior,probbase2,blocks,A11=A11)
    return(out)
  }
  ox_a2=optim(runif(ndv),
              f_a2,
              lower=rep(plim,ndv),
              upper=rep(1-plim,ndv),
              control=list(trace=6))
  
}



if (w_rec==5) {
  
  # Test 3-way agreeement. Faster to precompute. 
  s=dim(probbase)[1]; n=dim(va)[1]
  A111=array(0,dim=c(s,s,s))
  for (k1 in 3:s) {
    for (k2 in 2:k1) {
      for (k3 in 1:k2) {
        if ((blocks[k1]!= blocks[k2]) & (blocks[k2]!=blocks[k3]) & (blocks[k3]!= blocks[k1])) {
          A111[k1,k2,k3]=sum(va[,k1]*va[,k2]*va[,k3])
        }
      }
    }
  }
  A111=A111/n
  
  f_a3=function(v) {
    vx=pmax(pmin(v,1- plim),plim)
    probbase2=probbase
    probbase2[dv]=vx
    out=va_agreement3(va,prior,probbase2,blocks,A111=A111)
    return(out)
  }
  ox_a3=optim(runif(ndv),
              f_a3,
              lower=rep(plim,ndv),
              upper=rep(1-plim,ndv),
              control=list(trace=6))
  
}

output_list=list(
  seed=seed,
  sessioninfo=sessioninfo,
  rversion=rversion,
  nsim=nsim,
  dv=dv,
  w_rec=w_rec,
  p_true=p_true,
  va_mode=va_mode,
  ci_asm=ci_asm,
  ox_imputation_error=ox_imputation_error,
  ox_viability=ox_viability,
  ox_coherence=ox_coherence,
  ox_a2=ox_a2,
  ox_a3=ox_a3)
save(output_list,file=fname)

print("Done")


