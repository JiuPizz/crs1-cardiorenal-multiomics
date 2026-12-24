B <- 5000L
# Only uses unrounded scores and independently generated secondary ranks.
budget <- function(n) max(1L,as.integer(round(.25*n)))
win <- c(24,48,72,600)
validHosp <- function(h) all(is.finite(h)) && length(unique(h))>=2
guardScores <- function(s) stopifnot(nrow(s)>0,ncol(s)==4,all(is.finite(s)),all(s>=0 & s<=1))
selectK <- function(s,k,r) {
  o <- order(-s,r,method="radix")
  f <- logical(length(s)); f[o[seq_len(k)]] <- TRUE
  f
}
crossTie <- function(x,k) {
  if(k>=length(x))return(FALSE)
  x <- sort(x,decreasing=TRUE,method="radix")
  x[k]==x[k+1L]
}
# Lock all selections first. Secondary ranks belong to individual copies, not clusters.
locks <- function(scores,b=0) {
  guardScores(scores)
  n <- nrow(scores); k <- budget(n)
  hits <- vapply(1:4,function(j)crossTie(scores[,j],k),logical(1))
  nr <- if(!any(hits)) 1L else if(b==0)200L else 10L
  f <- array(FALSE,c(n,4,nr))
  for(r in seq_len(nr)) {
    if(any(hits)){
      set.seed(if(b==0)5100000L+r else 5300000L+100*b+r)
      ord <- sample.int(n)
    }else ord <- seq_len(n)
    for(j in 1:4) f[,j,r] <- if(!hits[j] && r>1L)f[,j,1] else selectK(scores[,j],k,ord)
  }
  stopifnot(all(colSums(f)==k))
  list(f=f,hits=hits,k=k)
}
tally <- function(z,gap,full=FALSE){
  n <- length(gap);k <- z$k
  y <- outer(ifelse(is.na(gap),Inf,gap),win,"<=")*1
  stopifnot(n==dim(z$f)[1],all(is.na(gap) | (gap>0 & gap<=600)))
  ev <- colSums(y)
  arm <- function(j) {
    p <- matrix(z$f[,j,],n);q <- matrix(z$f[,j+1L,],n)
    X <- p&q; L <- p&!q; G <- q&!p; N <- !p&!q
    all4 <- cbind(colSums(X),colSums(L),colSums(G),colSums(N))
    stopifnot(all(all4[,2]==all4[,3]),all(rowSums(all4)==n))
    count <- function(a) crossprod(a*1,y)
    tp <- count(p);tq <- count(q); add <- count(G);lost <- count(L)
    stopifnot(all(tq-tp==add-lost),all((k-tq)-(k-tp)==lost-add),
      all(count(X)+lost+add+count(N)==rep(ev,each=ncol(p))))
    dt <- colMeans(tq-tp)
    out <- cbind(net=1000*dt/n,sens=ifelse(ev==0,NA_real_,100*dt/ev),ppv=100*dt/k)
    if(!full)return(out)
    counts <- cbind(colMeans(count(X)),colMeans(lost),colMeans(add),colMeans(count(N)))
    list(diff=out,all=colMeans(all4),ev4=counts,ev=ev,tp=colMeans(tp),tq=colMeans(tq),
         turn=mean(all4[,3]/k),jac=mean(all4[,1]/(n-all4[,4])),
         vary=any(colSums(p)!=k)|any(rowSums(p)>0&rowSums(p)<ncol(p))|any(rowSums(q)>0&rowSums(q)<ncol(q)),
         groups=list(X[,1],L[,1],G[,1],N[,1]))
  }
  if(full)list(arm(1),arm(3)) else rbind(arm(1),arm(3))
}
summary4 <- function(v,boots,d=2){
  b <- boots[is.finite(boots)]
  ci <- if(length(b) && is.finite(v)) unname(quantile(b,c(.025,.975),type=7)) else c(NA,NA)
  c(round(c(v,ci),d),length(b))
}
direction <- function(t) if(is.na(t))"不可估" else if(t>0)"增加" else if(t<0)"减少" else "持平"
# Small and complementary cells are withheld as a block. No event counts for nested windows.
coarse <- function(x) {
  if(any(!is.finite(x[1:3])))return("不可估")
  paste0(direction(x[1]),"，区间外扩至[",floor(x[2]/10)*10,",",ceiling(x[3]/10)*10,"]")
}
intervals <- function(gap,z,sel,release){
  if(!release||z$vary)return(rep("受保护",4))
  vapply(1:4,function(i){
    t <- gap[sel[[i]] & !is.na(gap)]
    if(length(t)<10)return("受保护")
    paste(round(quantile(t,c(.5,.25,.75),names=FALSE)/12)*12,collapse=" / ")
  },"")
}
paired <- function(d,scores,release=TRUE) {
  stopifnot(nrow(d)==nrow(scores),validHosp(d$hospitalid),!anyDuplicated(d$rownum))
  z <- locks(scores)
  hh <- d$gap; h <- d$hospitalid
  stopifnot(all(!is.na(hh)==(d$A72_st==1)))
  point <- tally(z,hh,TRUE)
  res <- make_resampler(nrow(d),h)
  run <- function(ix,b) {
    force(ix)
    sel <- locks(scores[ix,,drop=FALSE],b)
    tally(sel,hh[ix])
  }
  bt <- array(NA_real_,c(8,3,B))
  for(b in seq_len(B)){
    set.seed(5200000L+b)
    ix <- res()
    bt[,,b] <- run(ix,b)
  }
  loo <- vapply(unique(h),function(hh1)run(which(h!=hh1),0)[c(4,8),1],numeric(2))
  common <- sum(apply(is.finite(bt),3,all))
  out <- lapply(1:2,function(a) {
    p <- point[[a]]; ix <- (a-1L)*4L+1:4; js <- 2*a-1:0
    tie <- any(z$hits[js])
    stopifnot(!p$vary||tie)
    full <- p$diff[4,1]
    stable <- if(full==0) {
      if(all(loo[a,]==0))"均持平" else if(any(loo[a,]>0)&&any(loo[a,]<0))"删院后正负均有" else "删院后可偏离零"
    } else if(any(loo[a,]*full<0)) "有反向" else if(any(loo[a,]==0)) "无反向，可至零" else "均同向"
    can <- release && all(p$all>=10) && !tie
    cells <- if(can) c(p$all,round(100*p$turn,2),round(p$jac,4)) else rep("受保护",6)
    list(cells=cells,stability=stable,tie=tie,vary=p$vary,
      interval=intervals(hh,p,p$groups,release),
      windows=lapply(1:4,function(i){
        s <- lapply(1:3,function(j)summary4(p$diff[i,j],bt[ix[i],j,],6))
        ok <- release && i==4 && min(p$tp[i],p$tq[i],p$ev[i]-p$tp[i],p$ev[i]-p$tq[i])>=10
        val <- if(ok)lapply(s,function(x)round(x[1:3],2)) else lapply(s,coarse)
        # For nonhistorical comparisons do not publish new arm marginals or nested exchange counts.
        ex <- if(!release)"受保护" else if(p$ev[i]==0)"零事件" else if(p$ev4[i,2]>0&&p$ev4[i,3]>0)"新增与失去并存" else if(sum(p$ev4[i,2:3])>0)"有交换，分格受保护" else "未见事件交换"
        list(ex=ex,move=direction(p$diff[i,1]),vals=val,valid=vapply(s,function(x)x[4],0),
            cov=if(!p$ev[i])"不可估" else if(ok)round(100*c(p$tp[i],p$tq[i])/p$ev[i],2) else "受保护",
            tp=if(ok)c(p$tp[i],p$tq[i]) else "受保护")
      }))
  })
  list(arms=out,common=common,B=B)
}
