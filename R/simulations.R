##' Simulate a set of VA answers in WHO20112 format consistent with a given 
##'  probbase, prior on CoDs, conditional dependency structure, and dependency 
##'  matrices. 
##' 
##' @name simulateVA_WHO2012
##' @description This function generates simulated completed verbal autopsy 
##'  questionnaires in WHO2012 format. It does this assuming a given probbase is
##'  'correct'; that is, gives the correct probability of answering a particular
##'  question given a particular cause of death.
##'  
##' It also assumes a dependency structure. We recommend using the preset 
##'  dependency structure, or learning a dependency structure from an existing
##'  set of VA answers using the function learn_VA_dependency. 
##' 
##' Technically, answers b_1,b_2,...,b_n, are simulated
##'  answers according to the hierarchical model:
##'  
##'  c ~ Multinomial(pi)   # Cause of death
##'  z_1,z_2,... z_i|c ~ MultivariateNormal(0,V_{c})  # 'Latent' answers
##'  b_j|c=1{z_j < qnorm(p_{c,j})}
##' 
##' where pi is a prior on cause of death (CoD) frequencies, V_{c} is a 
##'  variance matrix associated with CoD c, and p_{c,j}, coming 
##'  from a probbase, describes the probability of answering question j as 'yes'
##'  given CoD c. 
##'  
##' The input to our simulation is a probbase, a prior, and a list of matrices
##'  V where V[[c]] is the covariance matrix for  CoD c. 
##' 
##' IDs are added at the start of each column.
##' 
##' @param n number of simulated VA answers
##' @param probbase A probbase; defaults to null in which case a standard probbase is used. Must be of the same form as data(probbase).
##' @param letterprob Correspondences between probbase letters and probabilities. Defaults to null, in which case a standard lookup is used.
##' @param prior A prior on cause-of-death types; defaults to null in which case a standardised prior is used.
##' @param V A list of lists of variance matrices as above; defaults to null in which case a standardised list is used.
##' @param agefreq Vector of frequencies of ages (length 6); need not be normalised.
##' @param sexfreq Vector of sex frequencies (length 2).
##' @param va_colnames Column names for VA output
##' @param seed Random seed; set to time if NULL.
##' @return List of two values: one (VA) is simulated VA output, the other is parameters used in simulation.
##' @export
##' @examples
##' 
##' source("~/Research/VA/Git/Package_temp/imputeVA/R/simulations.R")
# 
# data(RandomPhysician)
# code=RandomPhysician$code1
# va=RandomPhysician[,1:246]
# rparam=learn_parameters_from_va(va,code)
# 
# # Get standard simulation settings
# load("~/Research/VA/Git/Package_temp/imputeVA/data/standard_simulation.RData")
# 
# # Set cause-of-death specific covariance matrices.
# load("~/Research/VA/Git/Package_temp/imputeVA/data/cod_subcategories.RData") # Load correspondence between CoDs in RandomPhysician and probbase
# V_rp=list()
# for (i in 1:ncol(standard_simulation$probbase)) {
#   xi=which(cod_subcategories[,1]==colnames(standard_simulation$probbase)[i])
#   subcat=cod_subcategories[xi,2]
#   if (subcat!="NA") V_rp[[i]]=rparam$V[[subcat]] else V_rp[[i]]=rparam$V0
# }
# names(V_rp)=colnames(probbase)
# 
# # Simulate a VA database (10k entries) 
# vax=simulateVA_WHO2012(10000,seed=32212,V=V_rp)
# 
##' 
simulateVA_WHO2012=function(
    n,
    probbase=NULL, 
    letterprob=NULL,
    prior=NULL,
    V=NULL,
    agefreq=NULL,
    sexfreq=NULL,
    va_colnames=NULL,
    seed=NULL) {
  
  if (is.null(seed)) {
    set.seed(as.numeric(Sys.time()))
  } else {
    set.seed(seed)
  }
  
  # Establish defaults for missing inputs
  if (any(is.null(probbase),is.null(letterprob),is.null(prior),is.null(V))) {
    # data("standard_simulation")
    load("~/Research/VA/Git/VA_imputation/Package_temp/imputeVA/data/standard_simulation.RData")
  }
  if (is.null(probbase)) {
    probbase=standard_simulation$probbase
  }
  if (is.null(letterprob)) {
    letterprob=standard_simulation$letterprob
  }
  if (is.null(prior)) {
    prior=standard_simulation$prior
  }
  if (is.null(V)) {
    V=standard_simulation$V
  }
  if (is.null(agefreq)) {
    agefreq=standard_simulation$agefreq
  }
  if (is.null(sexfreq)) {
    sexfreq=standard_simulation$sexfreq
  }
  if (is.null(va_colnames)) {
    va_colnames=standard_simulation$va_colnames
  }
  
  ## ID
  id=paste0("d",1:n)
  
  ## Age
  age=matrix("",n,length(agefreq))
  agegroup=sample(1:length(agefreq),n,prob=agefreq,rep=T)
  age[cbind(1:n,agegroup)]="Y"
  colnames(age)=names(agegroup)
  
  ## Sex
  sex=matrix("",n,length(sexfreq))
  sexgroup=sample(1:length(sexfreq),n,prob=sexfreq,rep=T)
  sex[cbind(1:n,sexgroup)]="Y"
  colnames(sex)=names(sexgroup)
  
  # Cause of death (latent)
  clist=colnames(probbase)
  cod=sample(clist[17:76],n,rep=T,prob=prior[17:76])
  
  # Remainder
  dat=matrix("",n,dim(probbase)[1])
  ex=letterprob$value; names(ex)=letterprob$grade
  
  # Numeric probbase
  probbase_numeric=suppressWarnings(matrix(as.numeric(ex[probbase]),nrow(probbase),ncol(probbase)))
  colnames(probbase_numeric)=colnames(probbase)
  probbase_numeric[which(is.na(probbase_numeric))]=0
  
  for (i in 1:length(clist)) {
    w=which(cod==clist[i])
    if (length(w)>0) {
      rprob=probbase_numeric[,i] #ex[probbase[,i]]
      #rprob[which(is.na(rprob))]=0
      lq=matrix(rmnorm(length(w),mean=rep(0,length(rprob)),varcov=V[[clist[i]]]),length(w),length(rprob))
      comp=outer(rep(1,length(w)),qnorm(rprob))
      ans=lq<comp
      xans=matrix(c("","Y")[1+ans],nrow(lq),ncol(lq))
      dat[w,]=xans
    }
  }
  dat[,1+(1:(ncol(age)+ncol(sex)))]=cbind(age,sex)
  
  # Put in correct format
  dat=as.data.frame(dat)
  dat[[1]]=id
  for (i in 2:dim(dat)[2]) dat[,i]=factor(dat[[i]],levels=c("Y","","."))
  
  colnames(dat)=va_colnames
  
  return(list(VA=dat,
              parameters=list(
                probbase=probbase,
                letterprob=letterprob,
                probbase_numeric=probbase_numeric,
                prior=prior,
                agefreq=agefreq,
                sexfreq=sexfreq,
                V=V
              )))
}


# General correlation matrix: given a 0-1 matrix with empirical correlation S1,
#  find a second correlation matrix S2 such that a Gaussian random variable 
#  with zero mean has the 0-1 matrix as an indicator. 
getcor=function(xva,blox) {
  
  gen_cor0=suppressWarnings(cor(xva,use="pairwise.complete"))
  gen_cor1=diag(nrow(gen_cor0))
  ofreq=colMeans(xva,na.rm=TRUE); ofreq[which(is.na(ofreq))]=0
  for (i in 1:max(blox)) {
    w=which(blox==i)
    if (length(w)>1) {
      sub=gen_cor0[w,w]
      xy=outer(ofreq[w],rep(1,length(w))); yx=t(xy)
      psub=p2n(sub,xy,yx); psub1=psub
      cx=1
      ex=eigen(psub1)$values
      while(cx>1e-3 & (min(Re(ex))<1e-2 | max(Im(ex)>0))) { # shrink matrix to pos def
        cx=0.99*cx
        psub1=psub*(1-diag(length(w)))*cx + diag(length(w))
        ex=eigen(psub1)$values
      }
      if (cx<= 1e-3) psub1=diag(length(w))
      gen_cor1[w,w]=psub1
    }
  }
  gen_cor1=(gen_cor1 + t(gen_cor1))/2 # symmetrise; for some reason this doesn't work
  return(gen_cor1) 
}



##' Simulate a set of VA answers in WHO20112 forat consistent with a given 
##'  probbase, prior on CoDs, conditional dependency structure, and dependency 
##'  matrices. 
##' 
##' @name learn_parameters_from_va
##' @description This function takes a set of VA data, and optionally a set of 
##'  assigned disease codes, and learns a covariance structure to simulate it. 
##' 
##' VA answers are tested for correlation, and grouped into approximate 
##'  conditionally-independent blocks. 
##'  
##' Codes NA as 'no'
##' 
##' @param n number of simulated VA answers
##' @param va A set of VA answers
##' @param code A vector containing (named) disease codes. 
##' @param blockmax maximum block size
##' @return A list of block-diagonal covariance matrices, one for each disease 
##'  code. 
##' @export
##' @examples
##'  See examples for simulate_va_WHO2012
learn_parameters_from_va=function(
    va,
    code=NULL,
    blockmax=dim(va)[2]) {
  
  # Convert VA to integers
  nq=dim(va)[2]
  cva=va; for (i in 1:ncol(cva)) cva[[i]]=as.character(cva[[i]])
  cva[is.na(cva)]="."
  cva[(cva=="")]="N"
  # conv=c("Y"=1,"N"=0,"."=-1)
  conv=c("Y"=1,"N"=0,"."=0)
  nva=matrix(conv[as.matrix(cva)],nrow(va),ncol(va))
  
  # If we have codes, use them, otherwise use whole dataset
  if (is.null(code)) code=rep("Unknown",dim(va)[1])
  t0=table(code)
  ncode=names(t0)[which(t0>=10)]
  nc=length(ncode)
  
  # Pairwise tests; just use general correlation
  tests=array(1,dim=c(nq,nq))
  mva=colMeans(nva,na.rm=T)
  xva=colSums(is.finite(nva))
  for (i in 2:nq) {
    for (j in 1:(i-1)) {
      vi=nva[,i]; vj=nva[,j]
      res=suppressWarnings(cor.test(vi,vj)$p.value)
      tests[i,j]=res
      tests[j,i]=res
    }
  }
  
  
  # Cluster for covariance. Use minimum and maximum blocksizes.
  k0=ceiling(nq/blockmax); bmax=nq
  while(bmax>blockmax) {
    blox=cutree(hclust(as.dist(tests)),k=k0)
    k0=k0+1
    bmax=max(table(blox))
  }
  bloxmat=outer(blox,blox,function(x,y) x==y)
  
  V_out=list()
  
  
  g0=getcor(nva,blox)
  # image(gen_cor[order(blox),order(blox)])
  
  for (i in 1:length(unique(ncode))) {
    if (t0[ncode[i]]>10) {
      w=which(code==ncode[i])
      sub_cor=getcor(nva[w,],blox)
      V_out[[i]]=sub_cor
    } else V_out[[i]]=g0
  }
  names(V_out)=ncode
  
  return(list(blocks=blox,V=V_out,V0=g0))
  
}



##' @name p2n
##' @description If (X,Y)~MVN(mean=c(0,0),variance=rbind(c(1,rho),c(rho,1))) 
##'  and cor(X<qnorm(a),Y<qnorm(b))=r, then given r, a, b, solves for rho 
##'  approximately. 
##'  
##' Uses a degree-ten polynomial approximation
##' 
##' @param xcor correlation of indicator variables
##' @param a threshold 1, as above
##' @param b threshold 2, as above
##' @return solution of equation as above. 
##' 
p2n=function(xcor,a,b) {
  
  #   b2n=function(a,b,r) {
  #     qa=qnorm(a); qb=qnorm(b)
  #     target=sqrt(a*b*(1-a)*(1-b))*r + a*b
  #     fr=function(rho) pmnorm(c(qa,qb),mean=c(0,0),varcov=rbind(c(1,rho),c(rho,1)))-target
  #     if (fr(0.99)*fr(-0.99) < 0) {
  #       ux=uniroot(fr,c(-0.99,0.99))
  #       return(ux$root)
  #     } else return(NA)
  #   }
  # 
  # nn=1000000
  # aa=1/(1+exp(-rnorm(nn,sd=2)))
  # bb=1/(1+exp(-rnorm(nn,sd=2)))
  # rr=pmin(1,pmax(-1,rnorm(nn,sd=0.33)))
  # dx=data.frame(aa,bb,rr,rho=rep(NA,nn))
  # for (i in 1:nn) {
  #   dx$rho[i]=b2n(aa[i],bb[i],rr[i])
  #   if ((i %% 10000)==0) print(i)
  # }
  # dx0=dx[which(!is.na(dx$rho)),]
  # deg=10
  # dx1=dx0
  # dx1$aa=qnorm(dx1$aa); dx1$bb=qnorm(dx1$bb);
  # nn=floor(dim(dx1)[1]/2); dx1a=dx1[1:nn,]; dx1b=dx1[(nn+1):dim(dx0)[1],]
  # l1=lm(rho~polym(aa,bb,rr,degree=deg,raw=TRUE),data=dx1a)
  # y2=predict(l1,newdata=dx1b)
  # par(mfrow=c(1,2))
  # plot(y2,dx1b$rho)
  # plot(l1$fitted.values,dx1a$rho)
  # 
  # l1c=l1$coefficients
  # terms=paste0(l1c[1])
  # for (i in 2:length(l1c)) {
  #   ni=names(l1c)[i]
  #   ix=unlist(strsplit(substring(ni,44,nchar(ni)),".",fixed=TRUE))
  #   terms[i]=paste0("(",l1c[i],")*(aa^",ix[1],
  #                   ")*(bb^",ix[2],")*(rr^",ix[3],")")
  # }
  # form=paste0(terms,collapse=" + ")
  # print(form)
  
  
  aa=qnorm(a); bb=qnorm(b); rr=xcor
  out=0.000155437383940755 + 
    (-2.46576649201711e-05)*(aa^1)*(bb^0)*(rr^0) + 
    (-0.000105114391043574)*(aa^2)*(bb^0)*(rr^0) + 
    (0.000246519496885033)*(aa^3)*(bb^0)*(rr^0) + 
    (-0.000303645755712534)*(aa^4)*(bb^0)*(rr^0) + 
    (-0.000220208915671345)*(aa^5)*(bb^0)*(rr^0) + 
    (0.000117885262910898)*(aa^6)*(bb^0)*(rr^0) + 
    (5.94448593330849e-05)*(aa^7)*(bb^0)*(rr^0) + 
    (-8.99732702757768e-06)*(aa^8)*(bb^0)*(rr^0) + 
    (-4.73458070993268e-06)*(aa^9)*(bb^0)*(rr^0) + 
    (-1.08042983611122e-07)*(aa^10)*(bb^0)*(rr^0) + 
    (0.000403221575197639)*(aa^0)*(bb^1)*(rr^0) + 
    (-0.000806773333795039)*(aa^1)*(bb^1)*(rr^0) + 
    (-6.28132736923196e-06)*(aa^2)*(bb^1)*(rr^0) + 
    (0.00526211844991422)*(aa^3)*(bb^1)*(rr^0) + 
    (-6.57676527509364e-05)*(aa^4)*(bb^1)*(rr^0) + 
    (-0.00185279557111216)*(aa^5)*(bb^1)*(rr^0) + 
    (2.20459092119484e-05)*(aa^6)*(bb^1)*(rr^0) + 
    (0.000162384041036247)*(aa^7)*(bb^1)*(rr^0) + 
    (-5.44090053762209e-06)*(aa^8)*(bb^1)*(rr^0) + 
    (-5.95056092072503e-06)*(aa^9)*(bb^1)*(rr^0) + 
    (-0.000483732553803503)*(aa^0)*(bb^2)*(rr^0) + 
    (9.82571676539191e-06)*(aa^1)*(bb^2)*(rr^0) + 
    (0.00148683021622206)*(aa^2)*(bb^2)*(rr^0) + 
    (0.000306078968441182)*(aa^3)*(bb^2)*(rr^0) + 
    (-0.000117173036558581)*(aa^4)*(bb^2)*(rr^0) + 
    (-0.000139974090745832)*(aa^5)*(bb^2)*(rr^0) + 
    (-5.38894487822983e-05)*(aa^6)*(bb^2)*(rr^0) + 
    (1.55848293409663e-05)*(aa^7)*(bb^2)*(rr^0) + 
    (5.56424540899932e-06)*(aa^8)*(bb^2)*(rr^0) + 
    (-0.00086568830029533)*(aa^0)*(bb^3)*(rr^0) + 
    (0.00339796199645789)*(aa^1)*(bb^3)*(rr^0) + 
    (5.69171984295738e-05)*(aa^2)*(bb^3)*(rr^0) + 
    (-0.0039925970172195)*(aa^3)*(bb^3)*(rr^0) + 
    (2.76051493384664e-05)*(aa^4)*(bb^3)*(rr^0) + 
    (0.000512197393567959)*(aa^5)*(bb^3)*(rr^0) + 
    (1.21522400078286e-05)*(aa^6)*(bb^3)*(rr^0) + 
    (-8.98142643196254e-06)*(aa^7)*(bb^3)*(rr^0) + 
    (6.01287086025693e-05)*(aa^0)*(bb^4)*(rr^0) + 
    (-0.000162043984634456)*(aa^1)*(bb^4)*(rr^0) + 
    (-0.000735865205370135)*(aa^2)*(bb^4)*(rr^0) + 
    (2.0617122289632e-05)*(aa^3)*(bb^4)*(rr^0) + 
    (6.52293845661529e-05)*(aa^4)*(bb^4)*(rr^0) + 
    (-8.52148996173494e-06)*(aa^5)*(bb^4)*(rr^0) + 
    (1.93311755640811e-06)*(aa^6)*(bb^4)*(rr^0) + 
    (0.000476139067331829)*(aa^0)*(bb^5)*(rr^0) + 
    (-0.000859765248486759)*(aa^1)*(bb^5)*(rr^0) + 
    (-3.43156862029608e-05)*(aa^2)*(bb^5)*(rr^0) + 
    (0.000526763926472771)*(aa^3)*(bb^5)*(rr^0) + 
    (-1.19574205341895e-05)*(aa^4)*(bb^5)*(rr^0) + 
    (-3.61498676649997e-05)*(aa^5)*(bb^5)*(rr^0) + 
    (6.4554859069407e-05)*(aa^0)*(bb^6)*(rr^0) + 
    (3.89923845095554e-05)*(aa^1)*(bb^6)*(rr^0) + 
    (0.000114828626781942)*(aa^2)*(bb^6)*(rr^0) + 
    (4.14072501796588e-06)*(aa^3)*(bb^6)*(rr^0) + 
    (-9.03067225671331e-06)*(aa^4)*(bb^6)*(rr^0) + 
    (-8.89014172576185e-05)*(aa^0)*(bb^7)*(rr^0) + 
    (-7.81260949566991e-06)*(aa^1)*(bb^7)*(rr^0) + 
    (3.76635288949844e-06)*(aa^2)*(bb^7)*(rr^0) + 
    (-9.26590434815379e-06)*(aa^3)*(bb^7)*(rr^0) + 
    (-1.55227785216941e-05)*(aa^0)*(bb^8)*(rr^0) + 
    (-4.99665817751357e-06)*(aa^1)*(bb^8)*(rr^0) + 
    (-3.84466460282001e-06)*(aa^2)*(bb^8)*(rr^0) + 
    (5.10437403171124e-06)*(aa^0)*(bb^9)*(rr^0) + 
    (1.82636677904366e-06)*(aa^1)*(bb^9)*(rr^0) + 
    (8.21706485051104e-07)*(aa^0)*(bb^10)*(rr^0) + 
    (1.61887813536931)*(aa^0)*(bb^0)*(rr^1) + 
    (-0.0048162947862526)*(aa^1)*(bb^0)*(rr^1) + 
    (0.153993853700454)*(aa^2)*(bb^0)*(rr^1) + 
    (0.0122079574374654)*(aa^3)*(bb^0)*(rr^1) + 
    (0.0719801776061687)*(aa^4)*(bb^0)*(rr^1) + 
    (-0.00745719221761)*(aa^5)*(bb^0)*(rr^1) + 
    (0.00166309230398423)*(aa^6)*(bb^0)*(rr^1) + 
    (0.00139280317247491)*(aa^7)*(bb^0)*(rr^1) + 
    (0.000239159173606566)*(aa^8)*(bb^0)*(rr^1) + 
    (-7.42029427973696e-05)*(aa^9)*(bb^0)*(rr^1) + 
    (-0.00430515341316747)*(aa^0)*(bb^1)*(rr^1) + 
    (0.0064065712250177)*(aa^1)*(bb^1)*(rr^1) + 
    (-0.00828927849304994)*(aa^2)*(bb^1)*(rr^1) + 
    (-0.00928730846928263)*(aa^3)*(bb^1)*(rr^1) + 
    (0.00422386864296986)*(aa^4)*(bb^1)*(rr^1) + 
    (0.0012699042590384)*(aa^5)*(bb^1)*(rr^1) + 
    (-0.000575689902814664)*(aa^6)*(bb^1)*(rr^1) + 
    (3.25824369917826e-05)*(aa^7)*(bb^1)*(rr^1) + 
    (3.19261098824362e-05)*(aa^8)*(bb^1)*(rr^1) + 
    (0.157120979461615)*(aa^0)*(bb^2)*(rr^1) + 
    (-0.000495260641099239)*(aa^1)*(bb^2)*(rr^1) + 
    (0.241983635633936)*(aa^2)*(bb^2)*(rr^1) + 
    (0.00226253199717725)*(aa^3)*(bb^2)*(rr^1) + 
    (-0.00299402179245382)*(aa^4)*(bb^2)*(rr^1) + 
    (-7.94102541101925e-05)*(aa^5)*(bb^2)*(rr^1) + 
    (-0.00140962878365239)*(aa^6)*(bb^2)*(rr^1) + 
    (0.00016097779594253)*(aa^7)*(bb^2)*(rr^1) + 
    (0.0110502315399881)*(aa^0)*(bb^3)*(rr^1) + 
    (-0.0032959626508287)*(aa^1)*(bb^3)*(rr^1) + 
    (0.00690360470526425)*(aa^2)*(bb^3)*(rr^1) + 
    (0.00595055842925371)*(aa^3)*(bb^3)*(rr^1) + 
    (-0.00145665057743269)*(aa^4)*(bb^3)*(rr^1) + 
    (-0.000470847094615287)*(aa^5)*(bb^3)*(rr^1) + 
    (-1.41781220263719e-05)*(aa^6)*(bb^3)*(rr^1) + 
    (0.0713608014611117)*(aa^0)*(bb^4)*(rr^1) + 
    (-0.00221240983280386)*(aa^1)*(bb^4)*(rr^1) + 
    (-0.00588601517816772)*(aa^2)*(bb^4)*(rr^1) + 
    (-0.00217397258386102)*(aa^3)*(bb^4)*(rr^1) + 
    (-0.000867740969689348)*(aa^4)*(bb^4)*(rr^1) + 
    (-0.000295689699628611)*(aa^5)*(bb^4)*(rr^1) + 
    (-0.00651237362645333)*(aa^0)*(bb^5)*(rr^1) + 
    (-0.000689537591585548)*(aa^1)*(bb^5)*(rr^1) + 
    (-0.00055453589095671)*(aa^2)*(bb^5)*(rr^1) + 
    (-0.000287897071640369)*(aa^3)*(bb^5)*(rr^1) + 
    (0.000220288996617952)*(aa^4)*(bb^5)*(rr^1) + 
    (0.00118175506280452)*(aa^0)*(bb^6)*(rr^1) + 
    (0.00155490676957539)*(aa^1)*(bb^6)*(rr^1) + 
    (-0.0011205086344504)*(aa^2)*(bb^6)*(rr^1) + 
    (0.000367631599265092)*(aa^3)*(bb^6)*(rr^1) + 
    (0.00107866200339054)*(aa^0)*(bb^7)*(rr^1) + 
    (8.4925309164347e-05)*(aa^1)*(bb^7)*(rr^1) + 
    (-3.90511827054194e-05)*(aa^2)*(bb^7)*(rr^1) + 
    (0.000347294785004155)*(aa^0)*(bb^8)*(rr^1) + 
    (-0.000130445000787997)*(aa^1)*(bb^8)*(rr^1) + 
    (-3.04605800237333e-05)*(aa^0)*(bb^9)*(rr^1) + 
    (-0.00361690512680858)*(aa^0)*(bb^0)*(rr^2) + 
    (0.012596682945989)*(aa^1)*(bb^0)*(rr^2) + 
    (-0.0283982288012754)*(aa^2)*(bb^0)*(rr^2) + 
    (-0.0117423851580687)*(aa^3)*(bb^0)*(rr^2) + 
    (0.0328919884274164)*(aa^4)*(bb^0)*(rr^2) + 
    (0.00460012466451092)*(aa^5)*(bb^0)*(rr^2) + 
    (-0.00530386839554475)*(aa^6)*(bb^0)*(rr^2) + 
    (-0.000433672834711797)*(aa^7)*(bb^0)*(rr^2) + 
    (-0.000190018303024016)*(aa^8)*(bb^0)*(rr^2) + 
    (-0.00900671242199665)*(aa^0)*(bb^1)*(rr^2) + 
    (0.533809056038243)*(aa^1)*(bb^1)*(rr^2) + 
    (-0.033984641022532)*(aa^2)*(bb^1)*(rr^2) + 
    (-1.96729774672806)*(aa^3)*(bb^1)*(rr^2) + 
    (0.0422817424900405)*(aa^4)*(bb^1)*(rr^2) + 
    (-0.0581882033258064)*(aa^5)*(bb^1)*(rr^2) + 
    (-0.0114680745047052)*(aa^6)*(bb^1)*(rr^2) + 
    (-0.00106185856781095)*(aa^7)*(bb^1)*(rr^2) + 
    (0.0130868348136995)*(aa^0)*(bb^2)*(rr^2) + 
    (-0.0140029402446516)*(aa^1)*(bb^2)*(rr^2) + 
    (0.00918598419449878)*(aa^2)*(bb^2)*(rr^2) + 
    (-0.0323324906940046)*(aa^3)*(bb^2)*(rr^2) + 
    (-0.0110770129554031)*(aa^4)*(bb^2)*(rr^2) + 
    (0.00255762364923108)*(aa^5)*(bb^2)*(rr^2) + 
    (0.00092501798437717)*(aa^6)*(bb^2)*(rr^2) + 
    (0.0269856999800542)*(aa^0)*(bb^3)*(rr^2) + 
    (-1.96071652608428)*(aa^1)*(bb^3)*(rr^2) + 
    (-0.0109531640013649)*(aa^2)*(bb^3)*(rr^2) + 
    (0.267618824751911)*(aa^3)*(bb^3)*(rr^2) + 
    (0.014730957658583)*(aa^4)*(bb^3)*(rr^2) + 
    (0.00311498145961001)*(aa^5)*(bb^3)*(rr^2) + 
    (-0.01100080530212)*(aa^0)*(bb^4)*(rr^2) + 
    (0.0147069082172989)*(aa^1)*(bb^4)*(rr^2) + 
    (-0.00985286381421208)*(aa^2)*(bb^4)*(rr^2) + 
    (0.00519884162684712)*(aa^3)*(bb^4)*(rr^2) + 
    (0.00016287162355905)*(aa^4)*(bb^4)*(rr^2) + 
    (-0.00879449210071235)*(aa^0)*(bb^5)*(rr^2) + 
    (-0.053053379022275)*(aa^1)*(bb^5)*(rr^2) + 
    (-0.00654948098607376)*(aa^2)*(bb^5)*(rr^2) + 
    (0.00383092967876382)*(aa^3)*(bb^5)*(rr^2) + 
    (0.0055881504684442)*(aa^0)*(bb^6)*(rr^2) + 
    (-0.00579254803860827)*(aa^1)*(bb^6)*(rr^2) + 
    (0.000964455235851981)*(aa^2)*(bb^6)*(rr^2) + 
    (0.000338783777715453)*(aa^0)*(bb^7)*(rr^2) + 
    (-0.00185202385799827)*(aa^1)*(bb^7)*(rr^2) + 
    (-0.000608780584592641)*(aa^0)*(bb^8)*(rr^2) + 
    (-0.937682175345588)*(aa^0)*(bb^0)*(rr^3) + 
    (0.0669220694508859)*(aa^1)*(bb^0)*(rr^3) + 
    (-0.965540711064828)*(aa^2)*(bb^0)*(rr^3) + 
    (-0.0738595007870735)*(aa^3)*(bb^0)*(rr^3) + 
    (1.50860891457194)*(aa^4)*(bb^0)*(rr^3) + 
    (-0.0028479061637264)*(aa^5)*(bb^0)*(rr^3) + 
    (0.187350514263808)*(aa^6)*(bb^0)*(rr^3) + 
    (0.0093875879646082)*(aa^7)*(bb^0)*(rr^3) + 
    (0.061374772632771)*(aa^0)*(bb^1)*(rr^3) + 
    (-0.0408679295529855)*(aa^1)*(bb^1)*(rr^3) + 
    (0.0736178312825493)*(aa^2)*(bb^1)*(rr^3) + 
    (-0.0610733230455386)*(aa^3)*(bb^1)*(rr^3) + 
    (0.0165141243012373)*(aa^4)*(bb^1)*(rr^3) + 
    (0.0312029382029666)*(aa^5)*(bb^1)*(rr^3) + 
    (0.00170219815203215)*(aa^6)*(bb^1)*(rr^3) + 
    (-1.02882536683349)*(aa^0)*(bb^2)*(rr^3) + 
    (-0.0323398689893839)*(aa^1)*(bb^2)*(rr^3) + 
    (10.7773429114047)*(aa^2)*(bb^2)*(rr^3) + 
    (-0.0524333513753839)*(aa^3)*(bb^2)*(rr^3) + 
    (-0.355724358840828)*(aa^4)*(bb^2)*(rr^3) + 
    (-0.00592881068681071)*(aa^5)*(bb^2)*(rr^3) + 
    (-0.114686644657706)*(aa^0)*(bb^3)*(rr^3) + 
    (0.0857380859093991)*(aa^1)*(bb^3)*(rr^3) + 
    (0.000515839849995309)*(aa^2)*(bb^3)*(rr^3) + 
    (0.0072798570442386)*(aa^3)*(bb^3)*(rr^3) + 
    (-0.0135700525713031)*(aa^4)*(bb^3)*(rr^3) + 
    (1.54491765218057)*(aa^0)*(bb^4)*(rr^3) + 
    (0.06359212967026)*(aa^1)*(bb^4)*(rr^3) + 
    (-0.378447206670631)*(aa^2)*(bb^4)*(rr^3) + 
    (-0.000660370153280046)*(aa^3)*(bb^4)*(rr^3) + 
    (0.0414728822362899)*(aa^0)*(bb^5)*(rr^3) + 
    (-0.00851447556170987)*(aa^1)*(bb^5)*(rr^3) + 
    (0.00707077170493188)*(aa^2)*(bb^5)*(rr^3) + 
    (0.181444103269122)*(aa^0)*(bb^6)*(rr^3) + 
    (-0.000205954598514967)*(aa^1)*(bb^6)*(rr^3) + 
    (0.00083219030775117)*(aa^0)*(bb^7)*(rr^3) + 
    (0.0582654389626858)*(aa^0)*(bb^0)*(rr^4) + 
    (-0.0937924175618522)*(aa^1)*(bb^0)*(rr^4) + 
    (0.239917993714369)*(aa^2)*(bb^0)*(rr^4) + 
    (0.033358176987036)*(aa^3)*(bb^0)*(rr^4) + 
    (-0.159778841146557)*(aa^4)*(bb^0)*(rr^4) + 
    (-0.0275601257236295)*(aa^5)*(bb^0)*(rr^4) + 
    (0.00461204110933534)*(aa^6)*(bb^0)*(rr^4) + 
    (0.0459916933336156)*(aa^0)*(bb^1)*(rr^4) + 
    (-3.27466321363161)*(aa^1)*(bb^1)*(rr^4) + 
    (0.23273589485233)*(aa^2)*(bb^1)*(rr^4) + 
    (-11.8154439268297)*(aa^3)*(bb^1)*(rr^4) + 
    (-0.0599375928127425)*(aa^4)*(bb^1)*(rr^4) + 
    (-0.399242095382815)*(aa^5)*(bb^1)*(rr^4) + 
    (-0.0473056551899642)*(aa^0)*(bb^2)*(rr^4) + 
    (0.184935659918376)*(aa^1)*(bb^2)*(rr^4) + 
    (-0.0245133563466198)*(aa^2)*(bb^2)*(rr^4) + 
    (0.0634934120714308)*(aa^3)*(bb^2)*(rr^4) + 
    (-0.0618255078730358)*(aa^4)*(bb^2)*(rr^4) + 
    (-0.154069675392178)*(aa^0)*(bb^3)*(rr^4) + 
    (-11.9030070610851)*(aa^1)*(bb^3)*(rr^4) + 
    (-0.0378787217408643)*(aa^2)*(bb^3)*(rr^4) + 
    (0.982142852417649)*(aa^3)*(bb^3)*(rr^4) + 
    (-0.0419680416367472)*(aa^0)*(bb^4)*(rr^4) + 
    (-0.12619191707568)*(aa^1)*(bb^4)*(rr^4) + 
    (0.0346959450252296)*(aa^2)*(bb^4)*(rr^4) + 
    (0.0239907213261728)*(aa^0)*(bb^5)*(rr^4) + 
    (-0.367170824174865)*(aa^1)*(bb^5)*(rr^4) + 
    (-0.00166275949867326)*(aa^0)*(bb^6)*(rr^4) + 
    (1.12250658265507)*(aa^0)*(bb^0)*(rr^5) + 
    (-0.292149593207336)*(aa^1)*(bb^0)*(rr^5) + 
    (4.17918779798415)*(aa^2)*(bb^0)*(rr^5) + 
    (0.200019505739248)*(aa^3)*(bb^0)*(rr^5) + 
    (3.05419545181827)*(aa^4)*(bb^0)*(rr^5) + 
    (-0.0328372138653153)*(aa^5)*(bb^0)*(rr^5) + 
    (-0.215752376447992)*(aa^0)*(bb^1)*(rr^5) + 
    (-0.0925634469452698)*(aa^1)*(bb^1)*(rr^5) + 
    (-0.385282500590179)*(aa^2)*(bb^1)*(rr^5) + 
    (0.473949987292759)*(aa^3)*(bb^1)*(rr^5) + 
    (-0.00660697450435117)*(aa^4)*(bb^1)*(rr^5) + 
    (4.37305660624933)*(aa^0)*(bb^2)*(rr^5) + 
    (0.124074443042935)*(aa^1)*(bb^2)*(rr^5) + 
    (14.6437219363445)*(aa^2)*(bb^2)*(rr^5) + 
    (0.181461168344565)*(aa^3)*(bb^2)*(rr^5) + 
    (0.162371437068663)*(aa^0)*(bb^3)*(rr^5) + 
    (-0.154842185102359)*(aa^1)*(bb^3)*(rr^5) + 
    (0.094551205409844)*(aa^2)*(bb^3)*(rr^5) + 
    (2.99040593892614)*(aa^0)*(bb^4)*(rr^5) + 
    (-0.0987882313437108)*(aa^1)*(bb^4)*(rr^5) + 
    (-0.0175579101743238)*(aa^0)*(bb^5)*(rr^5) + 
    (-0.351508422350644)*(aa^0)*(bb^0)*(rr^6) + 
    (0.192962795780464)*(aa^1)*(bb^0)*(rr^6) + 
    (-0.414251191812918)*(aa^2)*(bb^0)*(rr^6) + 
    (0.101239826687096)*(aa^3)*(bb^0)*(rr^6) + 
    (0.0334484029163793)*(aa^4)*(bb^0)*(rr^6) + 
    (-0.0153535952745056)*(aa^0)*(bb^1)*(rr^6) + 
    (-0.0999025400324779)*(aa^1)*(bb^1)*(rr^6) + 
    (-0.557618141908323)*(aa^2)*(bb^1)*(rr^6) + 
    (-3.68572920101527)*(aa^3)*(bb^1)*(rr^6) + 
    (0.171750116284471)*(aa^0)*(bb^2)*(rr^6) + 
    (-0.092083339347681)*(aa^1)*(bb^2)*(rr^6) + 
    (-0.280125790466323)*(aa^2)*(bb^2)*(rr^6) + 
    (0.164540221773481)*(aa^0)*(bb^3)*(rr^6) + 
    (-3.65087123835667)*(aa^1)*(bb^3)*(rr^6) + 
    (0.141807418974839)*(aa^0)*(bb^4)*(rr^6) + 
    (-1.97155070085856)*(aa^0)*(bb^0)*(rr^7) + 
    (0.393945158070186)*(aa^1)*(bb^0)*(rr^7) + 
    (-3.52450716061689)*(aa^2)*(bb^0)*(rr^7) + 
    (0.0217496195396178)*(aa^3)*(bb^0)*(rr^7) + 
    (0.354976852877355)*(aa^0)*(bb^1)*(rr^7) + 
    (0.259038072214588)*(aa^1)*(bb^1)*(rr^7) + 
    (0.0106036144298769)*(aa^2)*(bb^1)*(rr^7) + 
    (-3.61187170338637)*(aa^0)*(bb^2)*(rr^7) + 
    (0.0604099443115675)*(aa^1)*(bb^2)*(rr^7) + 
    (-0.0182728614046125)*(aa^0)*(bb^3)*(rr^7) + 
    (0.749060382385769)*(aa^0)*(bb^0)*(rr^8) + 
    (-0.100358395697089)*(aa^1)*(bb^0)*(rr^8) + 
    (0.0814626578615307)*(aa^2)*(bb^0)*(rr^8) + 
    (-0.0562266684329912)*(aa^0)*(bb^1)*(rr^8) + 
    (2.89107923004362)*(aa^1)*(bb^1)*(rr^8) + 
    (-0.204453638454221)*(aa^0)*(bb^2)*(rr^8) + 
    (1.35901693700101)*(aa^0)*(bb^0)*(rr^9) + 
    (-0.144076383478568)*(aa^1)*(bb^0)*(rr^9) + 
    (-0.217276749622328)*(aa^0)*(bb^1)*(rr^9) + 
    (-0.500150593430334)*(aa^0)*(bb^0)*(rr^10)
  
  out[which(is.na(out))]=0
  out=pmin(pmax(out,-1),1)
  return(out)
}


##' @name sanitise
##' @description 'Sanitises' a set of WHO2012 VAs by removing 'dontask' columns
##' @param va set of VA data in WHO2012 format, e.g. RandomVA1
##' @param probbase a probbase, e.g. data("probbase")
##' @return a 'sanitised' va
##' 
sanitise=function(va,probbase) {
  for (i in 14:246) {
    x=probbase[i,4:10]
    x=setdiff(x,c("","0"))
    if (length(x)>0) {
      j=match(toupper(x),toupper(colnames(va)))
      j=j[which(is.finite(j))]
      if (length(j)>0) {
        pb=rowSums(va[,j,drop=FALSE]=="Y")
        va[which(pb>0),i]=setdiff(unique(va[,i]),"Y")[1]
      }
    }
    y=probbase[i,12]
    y=setdiff(y,c("","0"))
    if (length(y)>0) {
      j=match(toupper(y),toupper(colnames(va)))
      pb=(va[,i,drop=FALSE]=="Y")
      va[which(pb>0),j]="Y"
    }
  }
  return(va)
}




##' @name fastVA
##' @description Implements an identical function to InterVA, but somewhat faster. 
##' Allows prior and probbase as inputs. 
##' 
##' Does not 'fix' VA elements; use the function ```sanitise``` for this. 
##' 
##' Does not name columns. 
##' 
##' @param va VA data in WHO2012 format
##' @param probbase_numeric a probbase, with numerical entries
##' @param prior a prior
##' @examples 
##' 
##' data("RandomVA1")
# va1=RandomVA1
# ix=InterVAx(va1,HIV="h",Malaria="h")
# iv=t(matrix(unlist(lapply(ix$VA,function(x) x$wholeprob)),63,dim(va1)[1]))
# w1=ix$VA[[1]]$wholeprob
# colnames(iv)=names(w1)
# ivsub=iv[,4:63]
# 
# ## Reproduce output
# 
# # Get standard probbase and causes
# data("probbase3"); probbase=probbase3
# data("causetext")
# 
# 
# # Probabilities for probbase; get numeric version
# lp=data.frame(
#   grade = c("I", "A+", "A", "A-", "B+", "B", "B-","B -", "C+", "C", "C-", "D+", 
#             "D", "D-", "E", "N", ""), 
#   value = c(1,0.8, 0.5, 0.2, 0.1, 0.05, 0.02, 0.02, 0.01, 0.005, 0.002, 0.001,
#             5e-04, 1e-04, 1e-05, 0, 0))                                                                                                                    -17L))
# ex=lp$value; names(ex)=lp$grade
# rprob=matrix(ex[probbase],nrow(probbase),ncol(probbase))
# colnames(rprob)=colnames(probbase)
# rprob[which(is.na(rprob))]=0
# 
# # Fix 'don't ask if'/'implies' type questions
# xva=sanitise(va1,probbase)
# 
# # Make corrections to prior for high HIV/malaria
# prior=rprob[1,]
# prior[19] = 0.05 # high HIV
# prior[21] = 0.05 # high malaria
# prior[39] = 0.05 # high malaria
# 
# # Reconstruct posterior
# rpost=fastVA(xva,rprob,prior)
# 
# # Get names right
# colnames(rpost)=causetext[4:63,2]
# 
# # Essentially the same
# image(rpost - ivsub)
fastVA=function(va,probbase_numeric,prior) {
  yva=(va=="Y")
  lp=pmax(log(probbase_numeric),-20)
  prior=prior[17:76]
  rpost=exp(yva %*% lp)
  rpost=t(t(rpost[,17:76])*prior)
  mp=rowSums(rpost)
  rpost=rpost/mp
  return(rpost)
}


## ADAM optimiser
ADAM = function(par, fn, gr,
                 lr=1e-3,
                 beta1=0.9,
                 beta2=0.999,
                 eps=1e-8,
                 maxit=10000) {
  
  m = rep(0, length(par))
  v = rep(0, length(par))
  
  par_init=par
  
  for(ii in 1:maxit) {
    
    g = gr(par)
    
    m = beta1*m + (1-beta1)*g
    v = beta2*v + (1-beta2)*g^2
    
    mhat = m/(1-beta1^ii)
    vhat = v/(1-beta2^ii)
    
    par = par - lr*mhat/(sqrt(vhat)+eps)
  }
  
  return(par)
}


##' @name interVA
##' @description Implements an identical function to InterVA, but somewhat faster. 
##' Allows prior and probbase as inputs. 
##' 
##' 
##' @param A an n x s matrix of (0,1,NA), with NA indicating MAR. 
##' @param probbase_numeric s x r matrix of probbase entries
##' @param prior length-r vector of prior values
##' @param parameters list; ignored, included for consistency
##' @examples 
##' 
interVA=function(A,probbase,prior,parameters=list(),return_diagnostics=FALSE) {
  yva=(A==1); yva[which(!is.finite(yva))]=0
  lp=log(probbase)
  rpost=exp(yva %*% lp)
  rpost=t(t(rpost)*prior)
  mp=rowSums(rpost)
  out=rpost/mp
  if (return_diagnostics) return(list(rpost=rpost,out=out))
  if (!return_diagnostics) return(out)
}

# Derivative for interVA.
# Returns array dy where
# dy[i,j1,j2,k]=d/dq_{kj1} P(A=a^i|D=j2)
# 
# ##' Example
# 
# # x1$blockprobs[i,j,b]= log[P(A_b=a_b^i|D=j)]
# dx$dvj[i,k,j]=d/dq_{kj} P(A_b=a_b|D=j), where k is in block b. 
#  
# 
# ##' Example
# n=7; s=9; nb=3; r=3
# tx=testva(r,s,n,nb,seed=2302)
# va_parameters=list(clist=tx$clist,sblocks=tx$sblocks,exact=TRUE)
# 
# prior=tx$prior
# probbase=tx$probbase
# blocks=tx$blocks
# va=tx$va
# clist=tx$clist
# 
# 
# 
# # Derivatives of block probabilities
# # x1$rpost[i,j]= log[P_x(A=a^i|D=j)]
# # dx$dpost[i,k,j]=d/dq_{kj} P_x(A=a^i|D=j), where k is in block b. 
# 
# 
# 
# db1=array(0,dim=c(n,s,r))
# db2=array(0,dim=c(n,s,r))
# 
# # Finite differences
# epsilon=1e-4
# for (i in 1:n) for (k in 1:s) for (j in 1:r) {
#   
#   b=blocks[k]
#   p1=probbase
#   p2=p1
#   p2[k,j]=p1[k,j]+epsilon
#   
#   
#   x1=interVA(va,p1,prior,return_diagnostics=TRUE)
#   x2=interVA(va,p2,prior,return_diagnostics=TRUE)
#   
#   db1[i,k,j]=(x2$rpost[i,j]-x1$rpost[i,j])/epsilon
#   
# }
# 
# # Exact derivatives
# dx=d_interVA(va,p1,prior,return_diagnostics=TRUE)
# db2=dx$dpost
# 
# # Difference
# print(max(abs(db1-db2)))
# 
# 
# 
# # Derivatives of VA - final
# # 
# # x1$out[i,j]= P_x(A=a^i|D=j)
# # dx$dy[i,j1,j2,k]=d/dq_{kj1} P_x(A=a^i|D=j2)
# dy1=array(0,dim=c(n,r,r,s))
# dy2=array(0,dim=c(n,r,r,s))
# 
# epsilon=1e-4
# 
# # Exact derivative
# dy2=dx$dy
# 
# # Finite differences
# for (i in 1:n) for (k in 1:s) for (j1 in 1:r) for (j2 in 1:r) {
#   
#   b=blocks[k]
#   p1=probbase
#   p2=p1
#   p2[k,j1]=p1[k,j1]+epsilon
#   
#   
#   x1=interVA(va,p1,prior,return_diagnostics=TRUE)
#   x2=interVA(va,p2,prior,return_diagnostics=TRUE)
#   
#   
#   dy1[i,j1,j2,k]=(x2$out[i,j2]-x1$out[i,j2])/epsilon
# }
# 
# # Compare
# print(max(abs(dy1-dy2)))
#
d_interVA=function(A,probbase,prior,parameters=list(),return_diagnostics=FALSE) {
  # d/d q_{k j1} num/denom
  n=dim(A)[1]; s=dim(A)[2]; r=length(prior)
  
  rp=interVA(A,probbase,prior,return_diagnostics=TRUE)$rpost
  dpost=array(0,dim=c(n,s,r))
  for (k in 1:s) {
    w=which(A[,k]==1)
    for (j in 1:r) {
      dpost[w,k,j]=rp[w,j]/probbase[k,j]
    }
  }
  
  dy=array(0,dim=c(n,r,r,s))
  num=rp
  dnum=dpost
  denom=rowSums(rp)
  
  # dy[i,j1,j2,k]=d/dq_{kj1} P_x(D=j1|A=a^i)
  for (i in 1:n) for (j1 in 1:r) for (j2 in 1:r) for(k in 1:s) {
    #P_x(D=j1|A=a^i)=num/denom
    if (j1==j2) dy[i,j1,j2,k]=(dnum[i,k,j1]*denom[i] - dnum[i,k,j1]*num[i,j1])/(denom[i]^2)
    if (j1!=j2) dy[i,j1,j2,k]=( - dnum[i,k,j1]*num[i,j2])/(denom[i]^2)
  }
  
  if (return_diagnostics) return(list(dpost=dpost,rp=rp,dy=dy))
  if (!return_diagnostics) return(dy)
  
}

##' VA algorithm satisfying assumption 1; old version for checking purposes
##' Assumes A is 0-1, with NAs in unused blocks, and unused blocks are the same 
##'  for all rows.
##' Can explicitly calculate multivariate normal (slow) or approximate (much 
##'  faster). 
##'
##' @param A an n x s matrix of (0,1,NA), with NA indicating MAR. 
##' @param probbase_numeric s x r matrix of probbase entries
##' @param prior length-r vector of prior values
##' @param parameters list with (named) entries: 
##'    sblocks, a numeric vector of length s indicating 
##'      covariance block membership; 
##'    clist: a list of length r containing sublists of
##'      length nb, where clist[[j]][[b]] is the 
##'      covariance matrix for block b, CoD j; and 
##'    exact is a Boolean value indicating whether to 
##'      use exact computations for multivariate normal. 
v_exact_old=function(A,probbase,prior,parameters=list(),clist,sblocks,exact=FALSE) {
  n=dim(A)[1]
  r_cod=dim(probbase)[2]
  s_q=dim(probbase)[1]
  n_bs=max(parameters$sblocks)
  
  logl=matrix(0,nrow(A),length(prior)) # to-be-populated likelihood
  
  
  for (i in 1:n) {
    for (j in 1:r_cod) {
      for (b in 1:n_bs) {
        wb=which(parameters$sblocks==b)
        px=probbase[wb,j]
        Asub=A[i,wb]
        if (!is.na(sum(Asub))) {
          l1=qnorm(px);
          sgn=rep(1,length(wb)); sgn[which(A[i,wb]==0)]=-1
          vc2=diag(sgn) %*% parameters$clist[[j]][[b]] %*% diag(sgn)
          m2=rep(0,length(wb))
          if (parameters$exact) {
            lk1=logC(pmnorm(l1*sgn,mean=m2,varcov=vc2))
          } else {
            lk1=pmvn(pmin(pmax(l1*sgn,-50),50),Cov=vc2,is_standardized=TRUE,log.p=TRUE)
            if (is.na(lk1)) lk1=logC(pmnorm(l1*sgn,mean=m2,varcov=vc2))
          }
          logl[i,j]=logl[i,j]+lk1
        }
      }
    }# P(A|d=j)
  }
  
  joint=t(t(exp(logl)) * prior)
  post=joint/rowSums(joint)
  
  #return(list(logl=logl,joint=joint,post=post))
  return(post)
}


# Generate a realistic set of VAs
realisticVA=function(n,seed=NULL,probbase,RandomPhysician,ci_asm=TRUE) {
  if (!is.null(seed)) set.seed(seed)
  
  
  # Raw data
  #RandomPhysician=raw_data$RandomPhysician # From openVA package: WHO2012 VAs with physician-coded CoDs
  #probbase=raw_data$probbase # raw probbase from openVA
  
  # CoD/question exclusions
  # Remove CoDs:
  #  1:16: not CoDs
  #  49:56: paediatric/neonatal
  #  57:67: external
  #  68:76: obstetric
  #  77:81: not CoDs
  # Remove questions:
  #  177:178: always 0
  #  213:224: external CoDs; direct questions
  #  237:246: circumstances; always 1
  #  >246: not in probbase
  cod_exclude=colnames(probbase)[c(1:16,49:56,57:67,68:76,77:81)]
  q_exclude=unique(c(probbase[c(177:178,213:224,237:246),2],
                     setdiff(colnames(RandomPhysician),probbase[,2]),
                     setdiff(probbase[,2],colnames(RandomPhysician)),
                     colnames(RandomPhysician)[which(colSums((RandomPhysician=="Y"))==0)],
                     colnames(RandomPhysician)[which(colSums((RandomPhysician=="Y"))==1000)],
                     colnames(RandomPhysician)[which(is.na(colSums((RandomPhysician=="Y"))))]))
  
  code=RandomPhysician$code1 # Physician coded causes of death
  va=RandomPhysician[,setdiff(colnames(RandomPhysician),q_exclude)] # VA questionnaire data
  
  # Get probbase 
  probbase0=probbase # Keep original
  rownames(probbase0)=probbase0[,2]
  probbase1=probbase0[
    setdiff(rownames(probbase0),q_exclude),
    setdiff(colnames(probbase0),cod_exclude)] # Removals 
  lp=c(1, 1, 0.7, 0.2, 0.9, 1, 0.02, 0.4, 0.01, 0.005, 0, 0, 0.2, 0, 0.00001, 0, 0) # hard-coded from interVA paper
  names(lp) = c("I", "A+", "A", "A-", "B+", "B", "B-", "B -","C+", "C", "C-", "D+", "D", "D-", "E", "N", "")
  probbase=matrix(lp[probbase1],nrow(probbase1),ncol(probbase1))
  probbase=pmin(pmax(probbase,plim),1-plim)
  colnames(probbase)=colnames(probbase1); rownames(probbase)=rownames(probbase1)
  
  # Learn covariance structure from data. MVN functions do not work with dim>20, so need smaller blocks for simulations.
  rparam=learn_parameters_from_va(va,code, blockmax=12)
  
  # Conditional independence blocks to use for methods; need to be bigger. 
  sblocks=rparam$blocks
  nbt=floor(dim(probbase)[1]/dim(probbase)[2])
  tx=table(sblocks)
  tm=tx
  while(!(all(tm > dim(probbase)[2]) & length(tm)>3)) {
    sm=sample(nbt,length(tx),rep=T); 
    m2=sm[sblocks]; 
    tm=table(m2)
  }
  blocks=m2
  
  
  # Some parameters
  r_cod=dim(probbase)[2] # number of CoDs; r in paper
  s_q=dim(probbase)[1] # number of questions; s in paper
  n_b=max(blocks) # number of blocks
  n_c=max(sblocks) # number of sub-blocks (used only for simulation)
  
  # Set cause-of-death specific covariance matrices. Physician-coded CoDs are
  #  much coarser than CoDs in probbase. 
  cod_subcategories=raw_data$cod_subcategories # lookup table
  clist=list()
  for (i in 1:r_cod) {
    xi=which(cod_subcategories[,1]==colnames(probbase)[i])
    subcat=cod_subcategories[xi,2]
    sublist=list()
    for (b in 1:n_c) {
      wb=which(sblocks==b)
      if (subcat!="NA") xmat=rparam$V[[subcat]][wb,wb] else xmat=rparam$V0[wb,wb]
      sublist[[b]]=xmat
    }
    clist[[i]]=sublist
  }
  names(clist)=colnames(probbase)
  
  
  # Prior
  nv=(RandomPhysician[,rownames(probbase)]=="Y")
  nv[which(is.na(nv))]=0
  afreq=colSums(nv)/dim(nv)[1]
  # Now probbase %*% prior = afreq, but overdetermined; constraints prior in (0,1)
  #  and sum(prior)=1
  cprior=constrOptim(rep(1/r_cod,r_cod),
                     function(x) sum(((probbase %*% x) - afreq)^2),
                     gr=NULL,
                     ui=rbind(diag(r_cod),-diag(r_cod),rep(1,r_cod),rep(-1,r_cod)),
                     ci=c(rep(0,r_cod),rep(-1,r_cod),0.99,-1.01))
  prior=cprior$par; prior=pmax(pmin(prior,0.999),0.001); prior=prior/sum(prior)
  
  names(prior)=colnames(probbase)
  
  # Simulate outcomes. If ci_asm=FALSE, simulate without conditional independence assumption.
  latent_cod=sample(1:r_cod,nsim,prob=prior,replace=TRUE)
  if (ci_asm) {
  clist0=clist
  va=matrix(NA,nsim,s_q)
  for (i in 1:r_cod) {
    w=which(latent_cod==i) 
    for (b in 1:max(sblocks)) {
      wb=which(sblocks==b)
      lsub=rmnorm(length(w),mean=0,varcov=clist[[i]][[b]])
      compsub=qnorm(probbase[wb,i])
      va[w,wb]=t(t(lsub)<compsub)
    }
  }
  } else {
    va=matrix(NA,nsim,s_q)
    nvc0=getcor(nv,blox=rep(1,dim(nv)[2]))
    for (i in 1:r_cod) {
      w=which(latent_cod==i) 
      wc=which(raw_data$RandomPhysician$code==colnames(nv)[i])
      if (length(wc)>10) nvc=getcor(nv[wc,],blox=rep(1,dim(nv)[2])) else nvc=nvc0
      outr=rmnorm(length(w),mean=0,varcov=nvc)
      csub=qnorm(probbase[,i])
      va[w,]=t(t(outr)<csub)
    }
  }
  
  
  return(list(prior=prior,probbase=probbase,clist=clist,blocks=blocks,sblocks=sblocks,va=va,latent_cod=latent_cod))
  
}


# Generate a simple set of VAs
testva=function(r,s,n,n_b,seed=NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  ## Temporary: simulate simple VA output
  #set.seed(202393)
  r_cod=r
  s_q=s
  
  npb=floor(s/n_b)
  blocks=sort(rep(1:n_b,2+npb)[1:s_q])
  sblocks=blocks
  
  prior=runif(r_cod); prior=prior/sum(prior)
  
  probbase=matrix(runif(s_q*r_cod),s_q,r_cod)
  
  clist=list()
  ns=20
  for (cc in 1:r_cod) {
    sublist=list()
    for (bb in 1:n_b) {
      wb=which(blocks==bb)
      r1=matrix(rnorm(length(wb)*ns),ns,length(wb))
      cmat=cor(r1)
      sublist[[bb]]=cmat
    }
    clist[[cc]]=sublist
  }
  
  latent_cod=sample(1:r_cod,n,prob=prior,replace=TRUE)
  clist0=clist
  va=matrix(NA,n,s_q)
  for (i in 1:r_cod) {
    w=which(latent_cod==i) 
    for (b in 1:max(sblocks)) {
      wb=which(sblocks==b)
      lsub=rmnorm(length(w),mean=0,varcov=clist[[i]][[b]])
      compsub=qnorm(probbase[wb,i])
      va[w,wb]=t(t(lsub)<compsub)
    }
  }
  
  return(list(prior=prior,probbase=probbase,clist=clist,blocks=blocks,sblocks=blocks,va=va,latent_cod=latent_cod))
}



##' VA algorithm satisfying assumption 1
##' Assumes A is 0-1, with NAs in unused blocks, and unused blocks are the same 
##'  for all rows.
##' Can explicitly calculate multivariate normal (slow) or approximate (much 
##'  faster). 
##'  
##' @param A an n x s matrix of (0,1,NA), with NA indicating MAR. 
##' @param probbase_numeric s x r matrix of probbase entries
##' @param prior length-r vector of prior values
##' @param parameters list with (named) entries: 
##'    sblocks, a numeric vector of length s indicating 
##'      covariance block membership; 
##'    clist: a list of length r containing sublists of
##'      length nb, where clist[[j]][[b]] is the 
##'      covariance matrix for block b, CoD j; and 
##'    exact is a Boolean value indicating whether to 
##'      use exact computations for multivariate normal. 
##' @param return_diagnostics return a range of partial calculations
v_exact=function(A,probbase,prior,parameters=list(),return_diagnostics=FALSE) {
  n=dim(A)[1]
  r_cod=dim(probbase)[2]
  s_q=dim(probbase)[1]
  n_bs=max(parameters$sblocks)
  
  logl=matrix(0,nrow(A),length(prior)) # to-be-populated likelihood
  
  blockprobs=array(0,dim=c(n,r_cod,n_bs)) # blockprobs[i,j,b]=P(A_b=a_b^i|D=j)
  
  for (b in 1:n_bs) {
    wb=which(parameters$sblocks==b)
    Asub=A[,wb]
    if (!is.na(sum(Asub))) {
      
      # index for each entry; paste entries
      At=apply(Asub,1,function(x) paste0(as.numeric(x),collapse=""))
      ut=unique(At)
      Ax=Asub[match(ut,At),,drop=FALSE]
      
      # use for CDF
      lx=qnorm(probbase[wb,])
      sgn=matrix(1,nrow(Ax),ncol(Ax)); sgn[which(Ax==0)]=-1
      
      ## Precompute block probabilities
      probmat=matrix(0,length(ut),r_cod)
      for (j in 1:r_cod) {
        l1=lx[,j];
        
        # general covariance
        vc=parameters$clist[[j]][[b]] 
        for (i in 1:length(ut)) {
          
          # specific covariance
          vc2=diag(sgn[i,]) %*% vc %*% diag(sgn[i,])
          m2=rep(0,length(wb))
          if (parameters$exact) {
            lk1=logC(pmnorm(l1*sgn[i,],mean=m2,varcov=vc2))
          } else {
            lk1=logC(pmvn(pmin(pmax(l1*sgn[i,],-50),50),Cov=vc2,is_standardized=TRUE,log.p=FALSE))
            if (is.na(lk1)) lk1=logC(pmnorm(l1*sgn[i,],mean=m2,varcov=vc2))
          }
          probmat[i,j]=lk1
        }
      }
      rownames(probmat)=ut
      
      blockprobs[,,b]=probmat[At,]
    }
  }
  
  logl=apply(blockprobs,1:2,sum)
  
  joint=t(t(exp(logl)) * prior)
  post=joint/rowSums(joint)
  
  if (return_diagnostics) return(list(blockprobs=blockprobs,logl=logl,joint=joint,post=post))
  if (!return_diagnostics) return(post)
}




# Derivative of v_exact with respect to probbase. 
# Returns array dy where
# dy[i,j1,j2,k]=d/dq_{kj1} P(A=a^i|D=j2)
# # 
# n=7; s=9; nb=3; r=3
# tx=testva(r,s,n,nb,seed=2302)
# va_parameters=list(clist=tx$clist,sblocks=tx$sblocks,exact=TRUE)
# 
# prior=tx$prior
# probbase=tx$probbase
# blocks=tx$blocks
# va=tx$va
# clist=tx$clist
# 
# 
# 
# Derivatives of block probabilities (interim calculation)
# x1$blockprobs[i,j,b]= log[P(A_b=a_b^i|D=j)]
# dx$dvj[i,k,j]=d/dq_{kj} P(A_b=a_b|D=j), where k is in block b. 
# 
# ##' Example
# 
# db1=array(0,dim=c(n,s,r))
# db2=array(0,dim=c(n,s,r))
# 
# # Finite differences
# epsilon=1e-4
# for (i in 1:n) for (k in 1:s) for (j in 1:r) {
#   
#   b=blocks[k]
#   p1=probbase
#   p2=p1
#   p2[k,j]=p1[k,j]+epsilon
#   
#   
#   x1=v_exact(va,p1,prior,parameters=va_parameters,return_diagnostics=TRUE)
#   x2=v_exact(va,p2,prior,parameters=va_parameters,return_diagnostics=TRUE)
#   
#   
#   db1[i,k,j]=(exp(x2$blockprobs[i,j,b])-exp(x1$blockprobs[i,j,b]))/epsilon
#   
# }
# 
# # Exact derivatives
# dx=dv_exact(va,p1,prior,parameters=va_parameters,return_diagnostics=TRUE)
# db2=dx$dvj
# 
# # Compare
# print(max(abs(db1-db2)))
# 
# 
# 
# # Derivatives of VA - final
# # x1$post[i,j]= P(A=a^i|D=j)
# # dx$dy[i,j1,j2,k]=d/dq_{kj1} P(A=a^i|D=j2)
# dy1=array(0,dim=c(n,r,r,s))
# dy2=array(0,dim=c(n,r,r,s))
# 
# # Finite differences
# epsilon=1e-4
# for (i in 1:n) for (k in 1:s) for (j1 in 1:r) for (j2 in 1:r) {
#   
#   b=blocks[k]
#   p1=probbase
#   p2=p1
#   p2[k,j1]=p1[k,j1]+epsilon
#   
#   
#   x1=v_exact(va,p1,prior,parameters=va_parameters,return_diagnostics=TRUE)
#   x2=v_exact(va,p2,prior,parameters=va_parameters,return_diagnostics=TRUE)
#   
#   dy1[i,j1,j2,k]=(x2$post[i,j2]-x1$post[i,j2])/epsilon
#   
# }
# 
# # Exact
# dy2=dx$dy
# 
# # Comapre
# print(max(abs(dy1-dy2)))
# 

dv_exact=function(A,probbase,prior,parameters,return_diagnostics=FALSE) {
  n=dim(A)[1]
  s=dim(A)[2]
  r=dim(probbase)[2]
  nb=max(parameters$sblocks)
  
  clist=parameters$clist
  blocks=parameters$sblocks
  exact=parameters$exact
  
  
  blist=list()
  for (b in 1:max(blocks)) blist[[b]]=which(blocks==b)
  
  # # Partial derivatives of MVNs
  # dvj=array(0,dim=c(n,dim(probbase))) # dvj[i,k,j]=d/dq_{kj} P(A_b=a_b^i|D=j), where k is in block b. 
  # 
  # for (i in 1:n) {
  #   for (j in 1:r) {
  #     for (b in 1:max(blocks)) {
  #       wb=blist[[b]] # questions in block b
  #       px=probbase[wb,j]
  #       Asub=A[i,wb]
  #       if (!is.na(sum(Asub))) {
  #         l1=qnorm(px);
  #         sgn=rep(1,length(wb)); sgn[which(A[i,wb]==0)]=-1
  #         vc=diag(sgn) %*% clist[[j]][[b]] %*% diag(sgn)
  # 
  #         for (k in 1:length(wb)) {
  #           rk=vc[k,-k,drop=TRUE]; vck=vc[k,k,drop=TRUE]; qk=l1[k]
  #           mk=sgn[k]*rk*qk/vck # conditional mean
  #           vk=vc[-k,-k] - outer(rk,rk)/vck
  # 
  #           if (exact) {
  #             cdvk=pmnorm((l1*sgn)[-k],mean=mk,varcov=vk)
  #           } else {
  #             cdvk=pmvn(pmin(pmax((l1*sgn)[-k],-50),50),mean=mk,Cov=vk,is_standardized=FALSE,log.p=FALSE)
  #           }
  #           dvk=dnorm(qk,sd=sqrt(vck))*cdvk
  #           dvj[i,wb[k],j]=dvk*sgn[k]*dqnorm(probbase[wb[k],j])
  #         }
  #       }
  #     }
  #   }
  # }
  # 
  
  dvj=array(0,dim=c(n,dim(probbase))) 
  
  qp=qnorm(probbase)
  
  ## Precompute block probability derivatives
  for (b in 1:nb) {
    wb=blist[[b]]
    Asub=A[,wb]
    
    # index for each entry; paste entries
    At=apply(Asub,1,function(x) paste0(as.numeric(x),collapse=""))
    ut=unique(At)
    Ax=Asub[match(ut,At),,drop=FALSE]
    
    dx=array(0,dim=c(length(ut),length(wb),r_cod))
    for (ib in 1:length(ut)) {
      Asub=Ax[ib,]
      for (j in 1:r_cod) {
        l1=qp[wb,j]
        if (!is.na(sum(Asub))) {
          sgn=rep(1,length(wb)); sgn[which(Asub==0)]=-1
          vc=diag(sgn) %*% clist[[j]][[b]] %*% diag(sgn)
          for (k in 1:length(wb)) {
            
            rk=vc[k,-k,drop=TRUE]; vck=vc[k,k,drop=TRUE]; qk=l1[k]
            mk=sgn[k]*rk*qk/vck # conditional mean
            vk=vc[-k,-k] - outer(rk,rk)/vck
            
            if (exact) {
              cdvk=pmnorm((l1*sgn)[-k],mean=mk,varcov=vk)
            } else {
              cdvk=pmvn(pmin(pmax((l1*sgn)[-k],-50),50),mean=mk,Cov=vk,is_standardized=FALSE,log.p=FALSE)
            }
            dvk=dnorm(qk,sd=sqrt(vck))*cdvk
            dx[ib,k,j]=dvk*sgn[k]*dqnorm(probbase[wb[k],j])
          }
        }
      }
    }
    dvj[,wb,]=dx[match(At,ut),,]
  }
  
  # Lazy fix
  dvj[which(!is.finite(dvj))]=0

  # Values of MVNs
  vj=array(1,dim=c(n,n_b,r)) # vj[i,b,j]= P(A_b=a_b|D=j), where k is in block b. 
  
  for (i in 1:n) {
    for (j in 1:r) {
      for (b in 1:n_b) {
        wb=which(blocks==b)
        px=probbase[wb,j]
        Asub=A[i,wb]
        if (!is.na(sum(Asub))) {
          l1=qnorm(px);
          sgn=rep(1,length(wb)); sgn[which(A[i,wb]==0)]=-1
          vc2=diag(sgn) %*% clist[[j]][[b]] %*% diag(sgn)
          m2=rep(0,length(wb))
          if (exact) {
            lk1=pmnorm(l1*sgn,mean=m2,varcov=vc2)
          } else {
            lk1=pmvn(pmin(pmax((l1*sgn),-50),50),Cov=vc2,is_standardized=TRUE,log.p=FALSE)
            if (is.na(lk1)) lk1=pmnorm(l1*sgn,mean=m2,varcov=vc2)
          }
          vj[i,b,j]=lk1
        }
      }
    }# P(A|d=j)
  }
  
  
  # Now put together. 
  # d/dq_{kj} V_j'(a^i) = d/dq_{kj} P(a^i|D=j')pi_j/P(a^i)
  #  = d/dq_{kj} num/denom
  num=array(0,dim=c(n,r))
  dnum=array(0,dim=c(n,r,s))
  denom=array(0,dim=c(n))
  ddenom=array(0,dim=c(n,r,s))
  
  for (i in 1:n) {
    for (j in 1:r) {
      num[i,j]=prior[j]*prod(vj[i,,j]) # P(A=a,D=j)
      for (k in 1:s) {
        b=blocks[k]
        dnum[i,j,k]=prior[j]*prod(vj[i,-b,j])*dvj[i,k,j]
      }
    }
  }
  ddenom=dnum
  
  for (i in 1:n) {
    denom[i]=sum(num[i,])
  }

  
  # finally, derivative with respect to each sample
  dy=array(0,dim=c(n,r,r,s))
  for (i in 1:n) {
    for (j1 in 1:r) {
      for (j2 in 1:r) {
        for (k in 1:s) {
          if (j1==j2) dy[i,j1,j2,k]=(dnum[i,j1,k]*denom[i] - num[i,j1]*ddenom[i,j1,k])/(denom[i]^2)
          if (j1!=j2) dy[i,j1,j2,k]=( - num[i,j2]*ddenom[i,j1,k])/(denom[i]^2)
        }
      }
    }
  }
  
  
  
  # Lazy fix
  dy[which(!is.finite(dy))]=0
  
  if (return_diagnostics) return(list(dvj=dvj,vj=vj,num=num,dnum=dnum,denom=denom,ddenom=ddenom,dy=dy))  
  if (!return_diagnostics) return(dy)
}


##' Derivative of qnorm
dqnorm=function(x) 2.506628*exp(0.5*qnorm(x)^2)

##' Auxiliary function
logC=function(x,lim=1e-50) log(pmax(x,lim))

##' @name imputation_accuracy
##' @description Makes a fast assessment of imputation accuracy using InterVA 
##' @param va VA data
##' @param probbase_numeric Numerical probbase
##' @param prior prior probabilities
##' @param blocks block structure
imputation_accuracy=function(va,probbase_numeric,prior,blocks) {
  bid=unique(blocks) 
  pred=matrix(NA,nrow(va),ncol(va))
  actual=pred
  for (i in 1:length(bid)) {
    w=which(blocks==bid[i])
    va_in=(va[,w,drop=FALSE]=="Y") # True answers
    va_out=va
    va_out[,w]="" # Set to missing
    xpost=fastVA(va_out,probbase_numeric,prior) # Posterior
    va_predicted=(xpost %*% t(probbase_numeric[w,17:76,drop=FALSE]))
    
    # Fill in predictions
    pred[,w]=va_predicted
    actual[,w]=va_in
  }
  return(-sum(actual*logC(pred) + (1-actual)*logC(1-pred)))
}



##' Auxiliary function
logC=function(x) log(pmin(pmax(x,1e-5),1-1e-5))

##' @name va_imputation_error
##' @description Evaluates the internal consistency of a candidate probbase and VA algorithm by assessing how well answers can be imputed. The lowest possible value is achieved if the probbase is correct and the VA algorithm returns correct probabilities given the correct probbase. Under an assumption that the VA returns reasonable answers, no other probbase-algorithm pair can return a value similarly low. 
##' 
##' We require an assumption that VA answers can be divided into blocks such that given a particular cause of death, answers in a given block do not depend on answers given in other blocks. 
##' 
##'  Technically, implements the function $I^V_A(q)$ specified below for a probbase $q$ and a VA algorithm $V$. We take $n$ as the number of samples, $k$ as the number of questions, and $r$ as the number of causes of death. 
##' 
##' Given 
##'  - a dataset $A$ of answers, given as a $n \times k$ numeric matrix, containing answers -1,0,1; -1 interpreted as MNAR
##'  - a candidate probbase $q$, given as a $k \times r$ numeric matrix,
##'  - a specification of block structure, where $B(k)$ denotes the block containing question $k$,
##'  - a function $V(.,.)$ as specfied below
##' 
##' I^V_A(q) = ... (complete this)
##'  
##' @param A A n x k matrix of answers, with -1 interpreted as MNAR
##' @param probbase A k x r matrix of probbase entries
##' @param prior prior probabilities pi
##' @param V a function taking three arguments: a vector of length s with NA indicating MAR, a probbase, and a prior, and returning a vector of length r. Should be vectorised over the first argument. 
##' @param blocks block structure; length-s vector of values 1:b specifying block for each question
##' @param ... passed to V
##' @return estimated imputation error
##' @example
##' 
### Quick demonstration of calibrated and miscalibrated VAs. Stand-alone.
##' #  For simplicity and tractability considers VA answers only in {0,1}.
##' 
##' #set.seed(348948)
##' 
##' 
##' # Real distribution. Start with a full PMF
##' nd=3; # number of CoDs
##' nq=c(4,5,6) # number of questions per block
##' 
##' # Block structure
##' n_b=length(nq)
##' blocks=c(); for (i in 1:n_b) blocks=c(blocks,rep(i,nq[i]))
##' 
##' # Marginals
##' Pi0=rep(NA,nd) # P(D=d)
##' PA0=list(); # P(A_B=a_B) across blocks
##' for (i in 1:length(nq)) {
##'   PA0[[i]]=rep(NA,2^nq[i])
##' }
##' 
##' # Generate a full distribution
##' seed1=sample(10^8,1)
##' d1=binaryADdist(Pi0,PA0,seed=seed1,m_alpha=50,m_beta=1/10)
##' Pi=d1$Pi # Marginals P(D=d)
##' PA=d1$PA # Partial marginals P(A_B=a_B)
##' q1=d1$Q # Probbase
##' V1=d1$VA # VA function
##' 
##' # Alternative nonsense probbase
##' r1=matrix(sample(q1),nrow(q1),ncol(q1))
##' 
##' 
##' # Sample 1000 VA samples
##' nsamp=10000
##' d1s=d1$sampler(nsamp)
##' Alpha=d1s$answers
##' Beta=d1s$latent_cod
##' 
##' 
##' # Second distribution with different probbase
##' seed2=sample(10^8,1)
##' d2=binaryADdist(Pi,PA,seed=seed2,m_alpha=50,m_beta=1/10)
##' q2=d2$Q # Probbase for second distribution
##' V2=d2$VA # VA function for second distribution
##' 
##' # Error and penalty for V1, q1: correct probbase and VA. Both are low
##' va_imputation_error(Alpha,probbase=q1,prior=Pi,V=V1,blocks)
##' va_viability(Alpha,probbase=q1,prior=Pi,V=V1)
##' 
##' # Error and penalty for V2, q2: incorrect probbase and VA, but calibrated. 
##' #  Error is higher, penalty is low
##' va_imputation_error(Alpha,probbase=q2,prior=Pi,V=V2,blocks)
##' va_viability(Alpha,probbase=q2,prior=Pi,V=V2)
##' 
##' # Error and penalty for V1, r1: incorrect probbase, and miscalibrated 
##' #  Error and penalty are high
##' va_imputation_error(Alpha,probbase=r1,prior=Pi,V=V1,blocks)
##' va_viability(Alpha,probbase=r1,prior=Pi,V=V1)
##' 
va_imputation_error=function(A, probbase,prior, V, blocks,...) {
  bid=unique(blocks)
  pred=matrix(NA,nrow(A),ncol(A))
  actual=pred
  for (i in 1:length(bid)) {
    w=which(blocks==bid[i])
    A_in=(A[,w,drop=FALSE]==1) # True answers
    A_out=A
    A_out[,w]=NA # Set to missing-at-random
    xpost=V(A_out,probbase,prior,...) # Posterior
    A_predicted=(xpost %*% t(probbase[w,]))
    
    # Fill in predictions
    pred[,w]=A_predicted
    actual[,w]=A_in
  }
  main=-sum(actual*logC(pred) + (1-actual)*logC(1-pred))
  
  
  
  return(main) 
}



##' @name va_viability
##' @description Evaluates the degree of miscalibration of a candidate probbase and VA algorithm given a set of VA answers.
##'  
##' @param A A n x k matrix of answers, with -1 interpreted as MNAR
##' @param probbase A k x r matrix of probbase entries
##' @param prior prior probabilities pi
##' @param V a function taking three arguments: a vector of length s with NA indicating MAR, a probbase, and a prior, and returning a vector of length r. Should be vectorised over the first argument. 
##' @param vf a matrix, as calculated in body of function, which does not depend on probbase. Faster to precompute
##' @param return_diagnostics return partial calculations
##' @param ... passed to V
va_viability=function(A, probbase,prior, V,vf=NULL,return_diagnostics=FALSE,...) {
  s=dim(probbase)[1] # number of questions
  r=dim(probbase)[2] # number of CoDs
  n=dim(A)[1]
  
  if (is.null(vf)) {
    unq=apply(A+1,1,function(x) paste0(x,collapse="")) # VA summaries; could convert to ternary
    vaf=as.character(factor(unq,levels=unique(unq))) # label common answers together
    tv=table(vaf)
    vf=tv[vaf]; vf[which(is.na(vf))]=0; vf=vf/n
  }
  
  va_all=V(A,probbase,prior,...) # general VA
  
  pmat1=matrix(0,s,r)
  pmat2=matrix(0,s,r)
  for (k in 1:s) {
    for (j in 1:r) {
      w=which(A[,k]==1)
      pmat1[k,j]= probbase[k,j]*prior[j] 
      pmat2[k,j]= sum(va_all[w,j]*vf[w])
    }
  }
  penalty=sum((pmat1-pmat2)^2)
  
  names(penalty)=""
  if (return_diagnostics) return(list(vf=vf,pmat1=pmat1,pmat2=pmat2,va_all=va_all,out=penalty))
  if (!return_diagnostics) return(penalty)
}




##' @name dva_viability
##' @description Partial derivative of 'viability' with respect to probbase. 
##'  
##' @param A A n x s matrix of answers, with -1 interpreted as MNAR
##' @param probbase An s x r matrix of probbase entries
##' @param prior prior probabilities pi
##' @param V a function taking three arguments: a vector of length s with NA indicating MAR, a probbase, and a prior, and returning a vector of length r. Should be vectorised over the first argument. 
##' @param dV a function taking the same arguments as V and returning an array of derivatives WRT probbase. 
##' @param vf faster to precompute
##' @param return_diagnostics return various interim computations
##' @param ... passed to V and dV
##' @return 
##' @example
##' 
##' n=7; s=9; nb=3; r=3
# tx=testva(r,s,n,nb,seed=2302)
# va_parameters=list(clist=tx$clist,sblocks=tx$sblocks,exact=TRUE)
# 
# prior=tx$prior
# probbase=tx$probbase
# blocks=tx$blocks
# va=tx$va
# clist=tx$clist
# 
# # Partial calculation
# 
# dp1_1=array(0,dim=c(s,r,s,r))
# dp2_1=array(0,dim=c(s,r,s,r))
# dp1_2=array(0,dim=c(s,r,s,r))
# dp2_2=array(0,dim=c(s,r,s,r))
# 
# # Finite differences - exact VA
# epsilon=1e-4
# x1=va_viability(va,probbase,prior,v_exact,parameters=va_parameters,return_diagnostics=TRUE)
# for (k in 1:s) for (j in 1:r) for (k1 in 1:s) for (j1 in 1:s){
#   
#   b=blocks[k]
#   p1=probbase
#   p2=p1
#   p2[k,j]=p1[k,j]+epsilon
#   
#   x2=va_viability(va,p2,prior,v_exact,parameters=va_parameters,return_diagnostics=TRUE)
#   
#   dp1_1[k,j,,]=(x2$pmat1-x1$pmat1)/epsilon
#   dp1_2[k,j,,]=(x2$pmat2-x1$pmat2)/epsilon
#   
# }
# dx=dva_viability(va,probbase,prior,v_exact,dv_exact,parameters=va_parameters,return_diagnostics=TRUE)
# dp2_1=dx$dpmat1
# dp2_2=dx$dpmat2
# 
# 
# print(max(abs(dp2_1-dp1_1)))
# print(max(abs(dp2_2-dp1_2)))
# 
# 
# # Viability - full derivative
# 
# db1=array(0,dim=c(s,r))
# db2=array(0,dim=c(s,r))
# 
# # Finite differences - exact VA
# epsilon=1e-4
# x1=va_viability(va,probbase,prior,v_exact,parameters=va_parameters,return_diagnostics=TRUE)
# for (k in 1:s) for (j in 1:r) {
#   
#   b=blocks[k]
#   p1=probbase
#   p2=p1
#   p2[k,j]=p1[k,j]+epsilon
#   
#   x2=va_viability(va,p2,prior,v_exact,parameters=va_parameters,return_diagnostics=TRUE)
#   
#   db1[k,j]=(x2$out-x1$out)/epsilon
#   
# }
# 
# # Exact derivatives
# db2=dva_viability(va,probbase,prior,v_exact,dv_exact,parameters=va_parameters,return_diagnostics=TRUE)
# 
# # Compare
# print(max(abs(db1-db2$out)))
# 
dva_viability=function(A, probbase,prior, V,dV,vf=NULL,return_diagnostics=FALSE,...) {
  s=dim(probbase)[1] # number of questions
  r=dim(probbase)[2] # number of CoDs
  n=dim(A)[1]
#  print("check1")
  
  vv=va_viability(A,probbase,prior,V,vf=vf,return_diagnostics=TRUE,...)
  vf=vv$vf
  pmat=vv$pmat1-vv$pmat2
  va_all=vv$va_all
#  print("check2")
  
  # va_all=V(Au,probbase,prior,...) # general VA
  dva_all=dV(A,probbase,prior,...) # derivative of VA WRT probbase
#  print("check3")
  
  
  # partial[k,j]=d/d q_{kj} V
  partial=matrix(0,nrow=nrow(probbase),ncol=ncol(probbase))
  
  dpmat1=array(0,dim=c(s,r,s,r))
  dpmat2=array(0,dim=c(s,r,s,r))
  
  lxk=list()
  vk=list()
  for (k in 1:s) {
    w=which(A[,k]==1)
    lxk[[k]]=w
    vk[[k]]=vf[w]
  }
  
#  print("check4")
  
  for (k in 1:s) {
    for (j in 1:r) {
      # Need partial derivatives of pmat entries
      mat1=0*pmat; mat1[k,j]=prior[j]
      
      mat2=0*pmat # (mat0-mat1)[k,j]=d/dq_{kj} pmat
      for (k1 in 1:s) {
        for (j1 in 1:r) {
          w=lxk[[k1]]
          v=vk[[k1]]
          mat2[k1,j1]=sum(dva_all[w,j,j1,k]*v)
        }
      }
      dpmat1[k,j,,]=mat1
      dpmat2[k,j,,]=mat2
      
      partial[k,j]=sum(2*pmat*(mat1-mat2))
    }
  }
#  print("check5")
  
  if (return_diagnostics) return(list(vv=vv,dva_all=dva_all,dpmat1=dpmat1,dpmat2=dpmat2,out=partial))
  if (!return_diagnostics) return(partial)
}




##' @name va_coherence
##' @description Coherence of VA algorithm with observed answers, under assumption of block-conditional independence
##'  
##' @param A A n x s matrix of answers, with -1 interpreted as MNAR
##' @param prior prior probabilities pi
##' @param V a function for which the first argument is a vector of length s with NA indicating MAR. Should be vectorised over the first argument (e.g. accept a matrix). 
##' @param Vmat a list of matrices of length max(blocks). The bth entry is an n x s_b matrix (where s_b is the size of the ith block) representing V(A_{b}). 
##' @param vf a matrix, as calculated in body of function, which does not depend on probbase. Faster to precompute
##' @param vfa a matrix, as calculated in body of function, which does not depend on probbase. Faster to precompute
##' @param ... passed to V
##' @return 
va_coherence=function(A, prior, blocks,V=NULL,Vmat=NULL,vf=NULL,vfa=NULL,...) {
  
  # Populate Vmat if null.
  if (is.null(Vmat)) {
    Vmat=list()
    for (b in 1:max(blocks)) {
      wb=which(blocks==b)
      Asub=A; Asub[,-wb]=NA
      Vmat[[b]]=V(Asub,...)
    }
  }
  
  # Tabulate questions
  n=dim(A)[1]
  r=length(prior)
  n_b=max(blocks)
  
  if (is.null(vf)) {
    unq=apply(A+1,1,function(x) paste0(x,collapse="")) # VA hashing; usually not that many questionnaires
    vaf=as.character(factor(unq,levels=unique(unq))) # label common answers together
    tv=table(vaf)
    vf=tv[vaf]; vf[which(is.na(vf))]=0; vf=vf/n
  }
  
  if (is.null(vfa)) {
    vfa=rep(1,length(vf))
    for (b in 1:n_b) {
      wb=which(blocks==b)
      unqb=apply(A[,wb,drop=FALSE]+1,1,function(x) paste0(x,collapse="")) # Hash block
      vafb=as.character(factor(unqb,levels=unique(unqb))) # label common answers together
      tvb=table(vafb)
      vfb=tvb[vafb]; vfb[which(is.na(vfb))]=0; vfb=vfb/n
      vfa=vfa*vfb
    }
  }
  
  mfact=matrix(1,n,r)
  for (b in 1:max(blocks)) mfact=mfact*Vmat[[b]]
  fact=as.vector(mfact %*% (prior^(1-n_b)))
  
  out= sum((vf - fact*vfa)^2)
  return(out)
}


##' @name va_agreement2
##' @description Pairwise agreement of VA answers with predicted values given probbase and prior
##'  
##' @param A A n x s matrix of answers, with -1 interpreted as MNAR
##' @param prior prior probabilities pi
##' @param probbase An s x r matrix of probbase entries
##' @param blocks block structure index
##' @param use_all Use all pairs of answers rather than just (1,1)
##' @param A11 a matrix, as calculated in body of function, which does not depend on probbase. Faster to precompute
##' @return 
va_agreement2=function(A,prior,probbase,blocks,use_all=FALSE,A11=NULL) {
  n=dim(A)[1]
  s=dim(A)[2]
  
  C0=matrix(1,s,s)
  for (b in 1:max(blocks)) {
    wb=which(blocks==b)
    C0[wb,wb]=0
  }
  
  if (is.null(A11)) {
    A11=matrix(0,s,s)
    for (k in 1:s) A11[k,]=colSums((A==1)*(A[,k]==1))
    A11=A11/n
  }
  
  B11=probbase %*% diag(prior) %*% t(probbase)
  
  out=sum(C0*(A11-B11)^2)
  
  if (use_all) {
    A00=matrix(0,s,s)
    for (k in 1:s) A00[k,]=colSums((A==0)*(A[,k]==0))
    A00=A00/n
    
    # A01=1-A00-A11 # redundant
    
    B00=(1-probbase) %*% diag(prior) %*% t(1-probbase)
    
    out=out + sum(C0*(A00-B00)^2)
  }
  
  return(out)
}

# Derivative
# 
# Example
# 
# # 
# epsilon=1e-6
# p1=probbase
# p2=p1
# p2[1,1]=p1[1,1]+epsilon
# 
# x1=va_agreement2(va,prior,p1,blocks)
# x2=va_agreement2(va,prior,p2,blocks)
# 
# dx=da2(va,prior,p1,blocks)
# 
# edx1=(x2-x1)/epsilon
# dx1=dx[1,1]
# 
# 
# print(edx1)
# print(dx1)
# 
# 

da2=function(A,prior,probbase,blocks,use_all=FALSE,A11=NULL,B11=NULL) {
  n=dim(A)[1]
  s=dim(probbase)[1]
  r=dim(probbase)[2]
  px=list()
  for (i in 1:s) px[[i]]=probbase[i,]
  
  if (is.null(A11)) {
    A11=matrix(0,s,s)
    for (k in 1:s) A11[k,]=colSums((A==1)*(A[,k]==1))
    A11=A11/n
  }  
  
  px=list()
  for (i in 1:s) px[[i]]=probbase[i,]
  
  if (is.null(B11)) {
    B11=probbase %*% diag(prior) %*% t(probbase)
  }
  
  
  pprod=array(0,dim=c(s,s,r))
  for (k1 in 2:s) {
    for (k2 in 1:k1) {
      pprod[k1,k2,]=px[[k1]]*px[[k2]]*prior
    }
  }
  
  C0=matrix(1,s,s)
  for (b in 1:max(blocks)) {
    wb=which(blocks==b)
    C0[wb,wb]=0
  }
  
  
  x2=0*probbase
  C11=C0*(B11-A11)
  
  for (k in 1:s) {
    for (j in 1:r) {
      x2[k,j]=sum(4*C11[k,]*probbase[,j]*prior[j])
    }
  }
  
  return(x2)
}






##' @name va_agreement3
##' @description Three-way agreement of VA answers with predicted values given probbase and prior
##'  
##' @param A A n x s matrix of answers, with -1 interpreted as MNAR
##' @param prior prior probabilities pi
##' @param probbase An s x r matrix of probbase entries
##' @param blocks block structure index
##' @param use_all Use all pairs of answers rather than just (1,1)
##' @param A111 an array, as calculated in body of function, which does not depend on probbase. Faster to precompute
##' @param return_diagnostics return interim calculations, for ongoing checks. 
##' @return 
va_agreement3=function(A,prior,probbase,blocks,use_all=FALSE,A111=NULL,return_diagnostics=FALSE) {
  n=dim(A)[1]
  s=dim(A)[2]
  
  # Precompute
  lx=list()
  for (i in 1:s) lx[[i]]=(A[,i]==1)
  
  px=list()
  for (i in 1:s) px[[i]]=probbase[i,]
  
  if (is.null(A111)) {
    A111=array(0,dim=c(s,s,s))
    for (k1 in 3:s) {
      for (k2 in 2:k1) {
        for (k3 in 1:k2) {
          if ((blocks[k1]!= blocks[k2]) & (blocks[k2]!=blocks[k3]) & (blocks[k3]!= blocks[k1])) {
            A111[k1,k2,k3]=sum(lx[[k1]]*lx[[k2]]*lx[[k3]])
          }
        }
      }
    }
    A111=A111/n
  }
  
  B111=array(0,dim=c(s,s,s))
  for (k1 in 3:s) {
    for (k2 in 2:k1) {
      for (k3 in 1:k2) {
        if ((blocks[k1]!= blocks[k2]) & (blocks[k2]!=blocks[k3]) & (blocks[k3]!= blocks[k1])) {
          B111[k1,k2,k3]=sum(px[[k1]]*px[[k2]]*px[[k3]]*prior)
        }
      }
    }
  }
  
  out=sum((A111-B111)^2)
  
  if (use_all) {
    A000=array(0,dim=c(s,s,s))
    A001=A000
    A011=A000
    B000=A000
    B001=A000
    B011=A000
    for (k1 in 3:s) {
      for (k2 in 2:k1) {
        for (k3 in 1:k2) {
          if ((blocks[k1]!= blocks[k2]) & (blocks[k2]!=blocks[k3]) & (blocks[k3]!= blocks[k1])) {
            A000[k1,k2,k3]=sums((A[,k1]==0)*(A[,k2]==0)*(A[,k3]==0))
            B000[k1,k2,k3]=sum((1-probbase[k1,])*(1-probbase[k2,])*(1-probbase[k3,])*prior)
            
            A001[k1,k2,k3]=sums((A[,k1]==0)*(A[,k2]==0)*(A[,k3]==1))
            B001[k1,k2,k3]=sum((1-probbase[k1,])*(1-probbase[k2,])*(probbase[k3,])*prior)
            
            A011[k1,k2,k3]=sums((A[,k1]==0)*(A[,k2]==1)*(A[,k3]==1))
            B011[k1,k2,k3]=sum((1-probbase[k1,])*(probbase[k2,])*(probbase[k3,])*prior)
          }
        }
      }
    }    
    A000=A000/n; A001=A001/n; A011=A011/n
    
    out=out + sum((A000-B000)^2) + sum((A001-B001)^2) + sum((A011-B011)^2)
  }
  
  
  if (return_diagnostics) {
    if (use_all) {
      return(list(out=out,
                  A111=A111,B111=B111,
                  A000=A000,B000=B000,
                  A001=A001,B001=B001,
                  A011=A011,B011=B011
                  ))
    } else {
      return(list(out=out,
                  A111=A111,B111=B111
      ))
    }
  } else return(out)
  
}

## Derivative 
da3=function(A,prior,probbase,blocks,use_all=FALSE,A111=NULL,B111=NULL) {
  n=dim(A)[1]
  s=dim(probbase)[1]
  r=dim(probbase)[2]
  px=list()
  for (i in 1:s) px[[i]]=probbase[i,]

  if (is.null(A111)) {
    lx=list()
    for (i in 1:s) lx[[i]]=(A[,i]==1)

    A111=array(0,dim=c(s,s,s))
    for (k1 in 3:s) {
      for (k2 in 2:k1) {
        for (k3 in 1:k2) {
          if ((blocks[k1]!= blocks[k2]) & (blocks[k2]!=blocks[k3]) & (blocks[k3]!= blocks[k1])) {
            A111[k1,k2,k3]=sum(lx[[k1]]*lx[[k2]]*lx[[k3]])
          }
        }
      }
    }
    A111=A111/n
  }
   
  
  px=list()
  for (i in 1:s) px[[i]]=probbase[i,]

  if (is.null(B111)) {
    B111=array(0,dim=c(s,s,s))
    for (k1 in 3:s) {
      for (k2 in 2:k1) {
        for (k3 in 1:k2) {
          if ((blocks[k1]!= blocks[k2]) & (blocks[k2]!=blocks[k3]) & (blocks[k3]!= blocks[k1])) {
            B111[k1,k2,k3]=sum(px[[k1]]*px[[k2]]*px[[k3]]*prior)
          }
        }
      }
    }
  }
  
  
  pprod=array(0,dim=c(s,s,r))
  for (k1 in 2:s) {
    for (k2 in 1:k1) {
      pprod[k1,k2,]=px[[k1]]*px[[k2]]*prior
    }
  }
  
  x2=0*probbase
  C111=B111-A111
  for (k in 1:s) C111[k,,]=C111[k,,]+C111[,k,]+C111[,,k]
  for (k in 1:s) {
    for (j in 1:r) {
      x2[k,j]=x2[k,j]+
        2*sum(C111[k,,]*pprod[,,j]) 
    }
  }
  
  
  
  return(x2)
  
}






##' Useful auxiliary function
binmat=function(ni) {
  matrix(as.numeric(intToBits(0:(2^ni -1))),32,(2^ni))[1:ni,]
}


# Auxiliary 3-way outer function, first argument taken as list
outerx=function(X,...) {
  lx=as.vector(X[[1]])
  if (length(X)>1) {
    for (i in 2:length(X)) {
      lx=as.vector(outer(lx,X[[i]],...))
    }
  }
  return(lx)
}

##' Find a matrix M with given row/column sums (assumed to sum to 1), 
##'  and optionally satisfying MG=R for a matrix R, where G is a matrix
##'  mapping question sequence probabilities to question probabilities.
##'   
##' Uses Sinkhorn-Knopp algorithm
##' 
##' @param v1 row sums
##' @param v2 column sums
##' @param R require MG=R
##' @param m_alpha for simulating random entries, use beta(m_alpha,m_beta)
##' @param m_beta for simulating random entries, use beta(m_alpha,m_beta)
##' @example
##' 
##' s=4 # num questions
##' r=3 # num CoDs
##' 
##' # PMF: P(A=a,D=j)
##' m0=matrix(runif(2^s * r), r,2^s)
##' m0=m0/sum(m0)
##' 
##' # R: P(A_k=1,D=j)
##' G=t(binmat(s))
##' R=m0%*%G
##' 
##' # Marginals
##' Pi=rowSums(m0)
##' PA=colSums(m0)
##' 
##' # Find a new M
##' m1=sk(PA,Pi,R)
##' 
##' # Verify
##' max(abs(rowSums(m1)-Pi))
##' max(abs(colSums(m1)-PA))
##' max(abs((m1 %*% G) - (m0 %*% G)))
sk=function(v1, v2, R = NULL, n_iter = 1000,seed=NULL,m_alpha=1,m_beta=1) {
  
  if (!is.null(seed)) set.seed(seed)
  
  aa=length(v1) # number of potential answer sets
  r=length(v2) # number of CoDs
  a=log2(aa) # number of questions
  
  # initialise
  M= matrix(rbeta(aa*r,m_alpha,m_beta),r,aa)
  M=M/sum(M)
  
  # If no conditions
  if (is.na(sum(v1)) & is.na(sum(v2)) & is.null(R)) return(M)
  
  # If column sums specified
  if (is.finite(sum(v1)) & is.na(sum(v2)) & is.null(R)) {
    v1=v1/sum(v1)
    for (i in 1:ncol(M)) M[,i]=M[,i]*v1[i]/sum(M[,i])
    return(M)
  }
  
  # If row sums specified
  if (is.finite(sum(v2)) & is.na(sum(v1)) & is.null(R)) {
    v2=v2/sum(v2)
    for (i in 1:nrow(M)) M[i,]=M[i,]*v2[i]/sum(M[i,])
    return(M)
  }
  
  # If both specified, or probbase specified
  # Set v1 and v2 if not set already
  if (is.na(sum(v1))) v1=colSums(M)
  if (is.na(sum(v2))) v2=rowSums(M)
  
  if (!is.null(R)) {
    # G maps M onto R
    G=t(binmat(a))
    
    # Moore-penrose pseudoinverse
    Gi = solve(t(G)%*%G)%*%t(G)
  }
  
  for (i in 1:n_iter) {
    # constrain MG=R
    if (!is.null(R)) {
      cx=(M %*% G - R) %*% Gi
      M=M-cx/2
      M[M < 0] <- 1e-12 # ensure positivity
    }
    # marginals
    row_scale= v2/rowSums(M)
    M=M*row_scale
    col_scale=v1/colSums(M)
    M=t(t(M)*col_scale)
  }
  return(M)
}



##' Generates a distribution and function associated with (some of)
##'  a given marginal over D, a given marginal over A, and a given 
##'  probbase. Assumes given covariance blocks. 
##' 
##' Finds
##'  - a matrix M of the full PMF P(A=a,D=d)
##'  - a matrix V of VA values P(D=d|A=a)
##'  - a corresponding lookup function for V
##'  - a probbase P(A_k=1|D=d)
##'  - a sampler function from the distribution
##' coherent with a given P(D=d)=Pi, P(A=a)=PA
##' 
##' @param Pi a vector of length r; set to all NA to generate
##' @param PA a list of b vectors of length |B_l|; set to all NA to generate
##' @param probbase a matrix with (k,j)th entry P(A_k=1|D=d); left as NULL for random-valued.
##' @param seed random seed
##' @return a list with eight elements: M; Pi; PA; R; Q; G; V; VA (function); sampler (function)
binaryADdist=function(Pi,PA,probbase=NULL,seed=NULL,m_alpha=1,m_beta=1) {
  
  if (!is.null(seed)) set.seed(seed)
  
  nd=length(Pi) # Number of causes of death (r)
  nq=unlist(lapply(PA,function(x) round(log2(length(x))))) # Number of questions in each block
  n_b=length(PA) # Number of blocks
  bi=rep(1:n_b,nq) # block index
  
  # Number of possible answer sequences in each block
  aa=unlist(lapply(PA,length))
  
  # Prior P(D=d)
  if (is.na(sum(Pi))) {
    if (!is.null(seed)) set.seed(seed)
    Pi=runif(length(Pi))
  }
  Pi=Pi/sum(Pi)
  
  # Marginal P(A=a)
  PA=lapply(PA,function(x) x/sum(x))
  
  # Matrix of PMF values P(A_B=a_B,D=d) for block B
  M=list()
  for (b in 1:n_b) {
    wb=which(bi==b)
    if (is.null(probbase)) rsub=NULL else rsub=t(probbase[wb,] %*% diag(Pi))
    Mb=sk(PA[[b]],Pi,R=rsub,seed=seed,m_alpha,m_beta)
    PA[[b]]=colSums(Mb)
    colnames(Mb)=apply(binmat(nq[b]),2,function(x) paste0(x,collapse=""))
    M[[b]]=Mb
  }
  
  # Full PMF P(A=a,D=d)
  Mt=matrix(NA,nd,2^sum(nq))
  nm=outerx(lapply(M,colnames),paste0)
  CM=lapply(M,function(x) diag(1/Pi) %*% x)
  for (d in 1:nd) Mt[d,]=outerx(lapply(CM,function(x) x[d,]))
  Mt=diag(Pi) %*% Mt
  colnames(Mt)=nm
  
  # Full marginals
  Xt=colSums(Mt)
  
  # Values V; P(D=d|A=a)
  # Vt=Mt %*% diag(1/Xt)
  Vt=0*Mt; for (i in 1:ncol(Mt)) Vt[,i]=Mt[,i]/Xt[i]
  
  # Values R=P(A_k=1,D=j)
  G=t(binmat(sum(nq))) 
  R = Mt %*% G
  
  # Values Q=P(A_k=1|D=j)
  Q = t(diag(1/Pi) %*% R)
  
  # Lookup table for VA values
  Vl=c()
  # Missing no blocks: just Vt
  Vl=cbind(Vl,Vt)
  # Missing one block:
  for (i in 1:b) {
    CM1=CM
    CM1[[i]]=1 + 0*CM1[[i]]
    colnames(CM1[[i]])=rep(paste0(rep("N",nq[i]),collapse=""),dim(CM1[[i]])[2])
    Mt1=Mt
    
    nm=outerx(lapply(CM1,colnames),paste0)
    for (d in 1:nd) Mt1[d,]=outerx(lapply(CM1,function(x) x[d,]))
    Mt1=diag(Pi) %*% Mt1
    colnames(Mt1)=nm
    
    Vt1=0*Mt1; 
    Xt1=colSums(Mt1)
    for (ii in 1:ncol(Mt1)) Vt1[,ii]=Mt1[,ii]/Xt1[ii]
    
    Vt1=Vt1[,unique(colnames(Vt1))]
    Vl=cbind(Vl,Vt1)
  }
  # Missing two blocks:
  for (i in 2:b) {
    for (j in 1:(i-1)) {
      CM1=CM
      CM1[[i]]=1 + 0*CM1[[i]]
      colnames(CM1[[i]])=rep(paste0(rep("N",nq[i]),collapse=""),dim(CM1[[i]])[2])
      CM1[[j]]=1 + 0*CM1[[j]]
      colnames(CM1[[j]])=rep(paste0(rep("N",nq[j]),collapse=""),dim(CM1[[j]])[2])
      Mt1=Mt
      
      nm=outerx(lapply(CM1,colnames),paste0)
      for (d in 1:nd) Mt1[d,]=outerx(lapply(CM1,function(x) x[d,]))
      Mt1=diag(Pi) %*% Mt1
      colnames(Mt1)=nm
      Vt1=0*Mt1; 
      Xt1=colSums(Mt1)
      for (ii in 1:ncol(Mt1)) Vt1[,ii]=Mt1[,ii]/Xt1[ii]
      
      Vt1=Vt1[,unique(colnames(Vt1))]
      Vl=cbind(Vl,Vt1)
    }
  }
  
  
  # Function for VA; allows two extra (ignored) arguments for compatibility with va_imputation_error
  VA=function(va,probbase,prior) {
    va[which(is.na(va))]="N"
    vid=apply(va,1,function(x) paste0(x,collapse=""))
    return(t(Vl[,vid]))
  }
  
  # Sample questions
  Nx=outer(1:nrow(Mt),colnames(Mt),function(x,y) paste0(x,y))
  nx=as.vector(Nx)
  px=as.vector(Mt)
  sampler=function(n) {
    s0=sample(nx,n,prob=px,replace=TRUE)
    m0=t(matrix(as.numeric(unlist(strsplit(s0,""))),nrow=nchar(s0)[1]))
    return(list(latent_cod=m0[,1],answers=m0[,2:ncol(m0)]))
  }
  
  return(list(M=Mt,Pi=Pi, PA=PA, R=R,V=Vt,Q=Q,G=G,VA=VA,sampler=sampler))
  
}
