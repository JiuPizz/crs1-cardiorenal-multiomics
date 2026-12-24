# A1. Aligned union frame, no row-level export. All estimates in percentage points.
pairframe <- function(h,v,m){
  cols <- c("rownum","grp","hospitalid","traj_class","A72_tm","A72_st","rsA72")
  stopifnot(!anyDuplicated(h$rownum),!anyDuplicated(v$rownum),setequal(h$rownum,v$rownum))
  v <- v[match(h$rownum,v$rownum),]
  stopifnot(all(vapply(cols,function(n)identical(h[[n]],v[[n]]),TRUE)))
  inc <- h$path>0 | v$path>0
  h <- h[inc,];v <- v[inc,]
  cl <- if(m)h$grp else h$hospitalid
  stopifnot(all(is.finite(cl)),length(unique(cl))>1,all(h$rsA72==1),all(h$traj_class%in%1:3))
  H <- h$path>0;V <- v$path>0;I <- H&V
  ev <- h$A72_st==1
  for(k in list(rep(TRUE,nrow(h)),ev,h$traj_class==1,h$traj_class==2,h$traj_class==3)){
    tab <- table(factor(h$path[k],levels=0:3),factor(v$path[k],levels=0:3))
    stopifnot(sum(tab)==sum(k),sum(tab[-1,-1])==sum(k&I),sum(k&H)+sum(k&V)-sum(k&I)==sum(k))
  }
  list(h=h,v=v,H=H,V=V,I=I,cl=cl,wh=weight(h$path[H]),m=m)
}
triplet <- function(d,w){
  s <- standard(d,w)
  c(C=d$C,S=s,T=d$C-s)
}
one <- function(z,i,verify=FALSE){
  ih <- i[z$H[i]];iv <- i[z$V[i]];ii <- i[z$I[i]]
  stopifnot(length(ih)+length(iv)-length(ii)==length(i))
  h <- evaluate(z$h,ih,verify);v <- evaluate(z$v,iv,verify)
  p <- evaluate(z$h,ii,verify);q <- evaluate(z$v,ii,verify)
  stopifnot(identical(p$C,q$C))
  a <- triplet(h,h$w);b <- triplet(p,h$w);c0 <- triplet(q,h$w);d <- triplet(q,v$w);e <- triplet(v,v$w)
  fh <- triplet(h,z$wh);fv <- triplet(v,z$wh)
  seq5 <- unname(c(a[3],b[3],c0[3],d[3],e[3]))
  terms <- diff(seq5)
  if(all(is.finite(seq5)))stopifnot(abs(sum(terms)-(e[3]-a[3]))<1e-9)
  raw <- c(a,b,c0,d,e,e-a,fh,fv,fv-fh)
  names(raw) <- paste0(rep(c('a','b','c','d','e','delta','fh','fv','fixed'),each=3),c('C','S','T'))
  # Same five-way valid draws for all terms, including endpoints and total.
  dec <- c(seq5,terms,seq5[5]-seq5[1]);names(dec) <- c('za','zb','zc','zd','ze','ab','bc','cd','de','sum')
  if(!all(is.finite(seq5)))dec[] <- NA_real_
  list(est=c(raw,dec),reason=c(H=h$reason,V=v$reason,IH=p$reason,IV=q$reason))
}
direction <- function(x) if(!is.finite(x))"不可估" else if(abs(x)<1e-12)"零" else if(x>0)"正" else "负"
loo <- function(z,pt){
  u <- unique(z$cl)
  a <- vapply(u,function(k)one(z,which(z$cl!=k))$est[c("eT","deltaT")],numeric(2))
  stability <- function(w,t) {
    q <- w[is.finite(w)]
    paste(if(!length(q))"均不可估" else if(any(q*t<0))"可反向" else if(any(q==0))"可至零" else if(t==0)"可离零" else "方向保持",
          if(length(w)>length(q))"部分不可估" else "均可估")
  }
  c(stability(a[1,],pt['eT']),stability(a[2,],pt['deltaT']))
}
rangeCI <- function(p,b,coarse=FALSE,places=4){
  y <- b[is.finite(b)]
  ci <- if(length(y)&&is.finite(p))unname(quantile(y,c(.025,.975),type=7)) else c(NA_real_,NA_real_)
  if(coarse){
    # Fixed release grid. Exact zeros are determined before rounding.
    ci <- c(floor(ci[1]*10)/10,ceiling(ci[2]*10)/10)
    places <- 1
  }
  list(value=round(unname(p),places),ci=round(ci,places),n=length(y),sign=direction(p),
       zero=is.finite(p)&&abs(p)<1e-12)
}
