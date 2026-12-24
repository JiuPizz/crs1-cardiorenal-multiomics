# Referenced Step 05A functions, no previous main
T0 <- 600
SEED <- 20261217L
make_resampler <- function(n, cluster = NULL) {
  if (is.null(cluster)) return(function() sample.int(n, n, replace = TRUE))
  ok <- !is.na(cluster)
  uniq <- sort(unique(cluster[ok]))
  idx_by <- split(which(ok), cluster[ok])
  function() unlist(idx_by[as.character(sample(uniq, length(uniq), replace = TRUE))], use.names = FALSE)
}

# ---- Fast Aalen-Johansen cumulative incidence of cause 1 at t0 -------------
aj_cif <- function(tm, st, t0) {
  ok <- is.finite(tm) & !is.na(st)
  tm <- tm[ok]; st <- st[ok]
  n <- length(tm)
  if (n == 0L) return(NA_real_)
  o <- order(tm); tm <- tm[o]; st <- st[o]
  ut <- unique(tm[tm <= t0])
  if (length(ut) == 0L) return(0.0)
  f <- factor(tm, levels = unique(tm))
  d_all <- tapply(st != 0L, f, sum)
  d_1 <- tapply(st == 1L, f, sum)
  n_tot <- tapply(rep(1L, n), f, sum)
  times <- as.numeric(levels(f))
  at_risk <- n - c(0L, cumsum(n_tot)[-length(n_tot)])
  keep <- times <= t0
  d_all <- d_all[keep]; d_1 <- d_1[keep]; at_risk <- at_risk[keep]
  s_prev <- c(1.0, cumprod(1.0 - d_all / at_risk))[seq_along(d_all)]
  sum(s_prev * d_1 / at_risk)
}
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(SEED)
tol <- 1e-9
same <- function(x,y) length(x)==length(y) && all(is.finite(x)) && all(is.finite(y)) && max(abs(x-y))<=tol
valid <- function(z,e=FALSE) nrow(z)>0 && all(is.finite(z$A72_tm) & z$A72_tm>=0.05 & z$A72_tm<=T0) &&
  all(z$A72_st %in% 0:2 & z$traj_class %in% 1:3 & z$path %in% 1:3 & z$j %in% 0:1) &&
  (!e || (all(is.finite(z$hospitalid)) && length(unique(z$hospitalid))>=2))
# Independent recursion. Death and discharge lower survival; censoring removes individuals after ties.
recAJ <- function(t,s,cut=T0) {
  if(!length(t))return(NA_real_)
  stopifnot(all(is.finite(t)),all(s %in% 0:2))
  times <- sort(unique(t))
  u <- match(t,times)
  exits <- tabulate(u,length(times)); cases <- tabulate(u[s==1],length(times))
  events <- tabulate(u[s!=0],length(times))
  Y <- length(t); alive <- 1; ans <- 0
  for(k in which(times<=cut)) {
    ans <- ans+alive*cases[k]/Y
    alive <- alive*(Y-events[k])/Y
    Y <- Y-exits[k]
  }
  ans
}
weight <- function(p) if(length(p)) tabulate(p,3)/length(p) else rep(NA_real_,3)
weightOK <- function(w) length(w)==3 && all(is.finite(w)) && all(w>0) && abs(sum(w)-1)<1e-12
# Independent strict evaluator. An absent pathway is never silently ignored.
evaluate <- function(z,idx,verify=FALSE) {
  p <- z$path[idx]; c <- z$traj_class[idx]; t <- z$A72_tm[idx]; s <- z$A72_st[idx]
  n <- length(idx); w <- weight(p)
  complete <- all(s!=0 | t==T0)
  rate <- function(use) {
    if(sum(use)<2)return(NA_real_)
    a <- t[use]; b <- s[use]
    if(verify || !complete) {
      h <- aj_cif(a,b,T0)
      stopifnot(same(h,recAJ(a,b)))
      if(complete)stopifnot(same(h,mean(b==1L)))
      return(h)
    }
    mean(b==1L)
  }
  crude <- 100*(rate(c==3)-rate(c==1))
  cells <- matrix(tabulate((c-1L)*3L+p,9L),3L,3L)
  diff <- vapply(1:3,function(k)100*(rate(c==3 & p==k)-rate(c==1 & p==k)),numeric(1))
  reason <- if(n<20) "total" else if(any(rowSums(cells)==0)) "absent" else if(any(cells[,c(1,3)]<2)) "group" else if(!weightOK(w)) "weight" else if(any(!is.finite(diff))) "AJ" else "ok"
  list(C=crude,w=w,delta=diff,reason=reason,zero=sum(tabulate((c[s==1]-1L)*3L+p[s==1],9L)==0 & as.vector(cells)>=2))
}
standard <- function(x,w) if(x$reason=="ok" && weightOK(w))sum(w*x$delta) else NA_real_
direction <- function(x) if(!is.finite(x))"不可估" else if(abs(x)<1e-12)"零" else if(x>0)"正" else "负"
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
rtol <- 1e-8;wtol <- 1e-12
# The independent engine receives the R1 column only. Pathway-major counts include class 2.
fresh <- function(u,i,verify=FALSE){
 c <- u$r1[i];p <- u$path[i];s <- u$A72_st[i];t <- u$A72_tm[i];n <- length(c)
 g <- c+3L*(p-1L)
 ct <- matrix(tabulate(g,nbins=9L),nrow=3)
 ev <- matrix(tabulate(g[s==1L],nbins=9L),nrow=3)
 stopifnot(sum(ct)==n,sum(ev)==sum(s==1),all(ct>=ev))
 w <- colSums(ct)/n
 complete <- all(s!=0|t==600)
 risk <- function(j){
   num <- c(sum(ev[j,]),ev[j,]);den <- c(sum(ct[j,]),ct[j,])
   prop <- ifelse(den>=2,num/pmax(1,den),NA_real_)
   if(!verify&&complete)return(prop)
   aj <- vapply(0:3,function(k){
      if(den[k+1]<2)return(NA_real_)
      keep <- c==j & (k==0|p==k)
      recAJ(t[keep],s[keep])
   },numeric(1))
   if(complete)stopifnot(all(abs(aj-prop)<1e-12,na.rm=TRUE))
   aj
 }
 r <- 100*(risk(3L)-risk(1L))
 why <- if(n<20)"total" else if(any(colSums(ct)==0))"absent" else if(min(ct[c(1,3),])<2)"group" else if(!weightOK(w))"weight" else if(any(!is.finite(r[-1])))"AJ" else "ok"
 z <- if(why=="ok")sum(r[-1]*colSums(ct))/n else NA_real_
 list(est=c(C=r[1],S=z,T=r[1]-z),w=w,why=why)
}
history <- function(d,i,verify=FALSE){
 z <- evaluate(d,i,verify);s <- standard(z,z$w)
 list(est=c(C=z$C,S=s,T=z$C-s),w=z$w,why=z$reason)
}
frame <- function(d,m){
 stopifnot(all(d$version%in%c("H","V")),!anyDuplicated(d[c('version','rownum')]))
 a <- lapply(split(d,d$version),function(x)x[order(x$rownum),])
 first <- a[[1]]
 samefields <- c("rownum","rsA72","A72_tm","A72_st","historical","r1","grp","hospitalid")
 for(x in a){
  stopifnot(all(vapply(samefields,function(k)identical(x[[k]],first[[k]]),TRUE)))
  stopifnot(all(x$path%in%0:3),all(x$rsA72[x$path>0]==1))
 }
 U <- Reduce('|',lapply(a,function(x)x$path>0))
 cl <- if(m)first$grp[U] else first$hospitalid[U]
 stopifnot(all(is.finite(cl)),length(unique(cl))>1)
 q <- lapply(a,function(x){
    x <- x[U,];stopifnot(all(x$A72_st%in%0:2),all(x$A72_tm>=.05&x$A72_tm<=T0),
     all(x$historical%in%1:3),all(x$r1%in%1:3))
    y <- x[c("path","A72_st","A72_tm")]
    list(inD=x$path>0,old=transform(y,traj_class=x$historical),new=transform(y,r1=x$r1))
 })
 list(arms=q,cl=cl)
}
once <- function(f,i,verify=FALSE){
 x <- list();y <- list();w <- numeric();a <- b <- character()
 for(key in names(f$arms)){
   u <- f$arms[[key]];idx <- i[u$inD[i]]
   h <- history(u$old,idx,verify);z <- fresh(u$new,idx,verify)
   x[[key]] <- h$est;y[[key]] <- z$est;a[key] <- h$why;b[key] <- z$why
   w[key] <- if(!length(idx))NA_real_ else max(abs(h$w-z$w))
 }
 combine <- function(vals){
   if(length(vals)==2L)vals$delta <- vals$V-vals$H
   for(v in vals)if(all(is.finite(v)))stopifnot(abs(v[1]-v[2]-v[3])<=rtol)
   unlist(vals)
 }
 list(old=combine(x),new=combine(y),w=w,a=a,b=b)
}
analyse <- function(d,m,N){
 f <- frame(d,m);n <- length(f$cl);rs <- make_resampler(n,f$cl)
 pt <- once(f,seq_len(n),TRUE)
 sims <- lapply(seq_len(N),function(b){
   set.seed((if(m)6100000L else 6200000L)+b)
   i <- rs();once(f,i)
 })
 matrixOf <- function(k)do.call(rbind,lapply(sims,'[[',k))
 a <- matrixOf('old');b <- matrixOf('new')
 w <- rbind(pt$w,matrixOf('w'));whyA <- matrixOf('a');whyB <- matrixOf('b')
 ispair <- length(f$arms)==2
 if(ispair)for(t in list(a,b))for(k in c("C","S","T")){
    hh <- t[,paste0("H.",k)];vv <- t[,paste0("V.",k)];dd <- t[,paste0("delta.",k)]
    stopifnot(all(is.finite(dd)==(is.finite(hh)&is.finite(vv))),all(abs(dd-(vv-hh))<=rtol,na.rm=TRUE))
 }
 ok <- function(x,y)identical(is.finite(x),is.finite(y))&&all(abs(x-y)<=rtol,na.rm=TRUE)
 out <- setNames(lapply(names(pt$old),function(k){
   j <- match(k,names(pt$old))
   h <- a[,j];r <- b[,j]
   v <- pt$old[j];u <- pt$new[j]
   coarse <- !startsWith(k,"H.")
   # Same disclosure grid as 05A table 01. No effect interval for an identity.
   list(old=rangeCI(unname(v),h,coarse,2),new=rangeCI(unname(u),r,coarse,2),
     joint=sum(is.finite(h)&is.finite(r)),point=ok(unname(v),unname(u)),within=ok(h,r),
     sync=all(is.finite(h)==is.finite(r)))
 }),names(pt$old))
 reasons <- function(x)lapply(seq_len(ncol(x)),function(i)as.list(table(x[,i])))
 list(items=out,N=N,paired=ispair,weight=all(w<=wtol,na.rm=TRUE),failureSync=identical(whyA,whyB)&&identical(pt$a,pt$b),
      oldReasons=reasons(whyA),newReasons=reasons(whyB),pointOld=as.list(pt$a),pointNew=as.list(pt$b),
      validAll=sum(rowSums(is.finite(a)&is.finite(b))==ncol(a)),
      sameIndex=TRUE,identities=TRUE,early=any(d$A72_st==0&d$A72_tm<600,na.rm=TRUE),
      rng=RNGkind(),R=as.character(getRversion()))
}
