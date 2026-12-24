screen06 <- function(entry, db, arm, N=5000L) {
stopifnot(db %in% c('mimic','eicu'))
ism <- db=='mimic'
stopifnot(identical(names(entry),c("version","rownum","cluster","path","r1","A72_st","A72_tm")))
stopifnot(all(entry$path%in%1:3), all(entry$r1%in%1:3),all(entry$A72_st%in%0:2),all(entry$A72_tm>=.05&entry$A72_tm<=600))
check <- function(d){
  i <- seq_len(nrow(d))
  t <- fresh(d,i,TRUE)
  orig <- history(transform(d,traj_class=r1),i,TRUE)
  stopifnot(identical(is.finite(orig$est),is.finite(t$est)),all(abs(t$est-orig$est)<=rtol,na.rm=TRUE),
        t$why==orig$why,all(abs(t$w-orig$w)<=wtol,na.rm=TRUE))
  t
}
seed <- (if(ism)7100000L else 7200000L)+switch(arm,H=0L,Q=10000L,U=20000L,QU=30000L,W=40000L,stop("scope"))
fdraw <- function(x,y=NULL){
  across <- !is.null(y)
  key <- union(x$rownum,if(across)y$rownum else numeric())
  cl <- x$cluster[match(key,x$rownum)]
  if(across) {
    cl2 <- y$cluster[match(key,y$rownum)]
    stopifnot(all(cl==cl2,na.rm=TRUE));cl[is.na(cl)] <- cl2[is.na(cl)]
  }
  stopifnot(!anyNA(cl),length(unique(cl))>1)
  idx <- make_resampler(length(key),cl)
  ix <- match(key,x$rownum);iy <- if(across)match(key,y$rownum) else NULL
  sim <- matrix(NA_real_,N,3);why <- character(N)
  for(b in seq_len(N)) {
    set.seed(seed+b+if(across)50000L else 0L)
    ids <- idx()
    u <- fresh(x,ix[ids][!is.na(ix[ids])])
    v <- if(across) fresh(y,iy[ids][!is.na(iy[ids])]) else NULL
    why[b] <- if(u$why!="ok")u$why else if(across)v$why else "ok"
    if(why[b]=="ok"){
      sim[b,] <- if(across) v$est-u$est else u$est
      stopifnot(abs(sim[b,1]-sim[b,2]-sim[b,3])<=rtol)
    }
  }
  n <- sum(why=="ok")
  iv <- if(n) t(apply(sim,2,quantile,c(.025,.975),na.rm=TRUE,type=7)) else NULL
  list(valid=n,fail=as.list(table(why[why!="ok"])),ci=iv)
}
one <- function(){
  x <- entry[entry$version==0,]; y <- entry[entry$version==1,]
  stopifnot(!anyDuplicated(x$rownum),!anyDuplicated(y$rownum))
  u <- check(x)
  if(arm=="H"&&nrow(y)==0) return(list(why=u$why,values=unname(u$est)))
  if(u$why!="ok")return(list(why=u$why))
  if(arm=="H")return(list(why=u$why,self=fdraw(x),value=unname(u$est)))
  v <- check(y)
  if(v$why!="ok")return(list(why=v$why))
  list(why="ok",value=unname(v$est),self=fdraw(y),change=unname(v$est-u$est),pair=fdraw(x,y))
}

one()
}
