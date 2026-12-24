sensitivity <- function(d, db, pooled, tag='H', N=5000L) {
stopifnot(db %in% c("mimic","eicu"),length(pooled)==3)
pooled <- pooled/sum(pooled)
base <- if(db=="mimic")6100000L else 6200000L
seed <- base+switch(tag,H=0L,Z=2010000L,F=2020000L,G=2020000L,R=2030000L,U=2040000L,stop())
stopifnot(identical(names(d),c("cluster","path","r1","A72_st","A72_tm")),weightOK(pooled),
          all(is.finite(d$cluster)),all(d$path%in%0:3),all(d$r1%in%1:3),all(d$A72_st%in%0:2),
          all(d$A72_tm>=.05 & d$A72_tm<=600))
H <- tag=='H'; active <- d$path>0
run <- function(){
 if(sum(active)<20 || length(unique(d$cluster[active]))<2)return(list(status="support",reason="size or clusters"))
 f <- function(idx,check=FALSE){
   ii <- idx[active[idx]]
   r <- fresh(d,ii,check)
   if(r$why!="ok")return(list(x=rep(NA_real_,6),why=r$why))
   if(!H)return(list(x=c(r$est,rep(NA_real_,3)),why="ok"))
   g <- d$r1[ii]; p <- d$path[ii]
   b <- evaluate(transform_d,ii,check)
   stopifnot(b$reason=="ok",abs(b$C-r$est[1])<1e-8,abs(standard(b,b$w)-r$est[2])<1e-8)
   z <- vapply(list(pooled,weight(p[g==1]),weight(p[g==3])),function(w)b$C-standard(b,w),numeric(1))
   list(x=c(r$est,z),why=if(all(is.finite(z)))"ok" else "weight")
 }
 transform_d <- transform(d,traj_class=r1)
 pt <- f(seq_len(nrow(d)),TRUE)
 if(pt$why!="ok")return(list(status="support",reason=pt$why))
 stopifnot(abs(pt$x[1]-pt$x[2]-pt$x[3])<1e-8)
 sampleD <- make_resampler(nrow(d),d$cluster)
 vals <- matrix(NA_real_,N,6); err <- character(N)
 for(b in seq_len(N)){
    set.seed(seed+b)
    r <- f(sampleD());vals[b,] <- r$x;err[b] <- r$why
 }
 labels <- c('C','S','T','pooled','stable','worsening')
 out <- list()
 for(k in seq_len(if(H)6 else 3)){
   good <- is.finite(vals[,k]);v <- pt$x[k]
   ci <- if(any(good))unname(quantile(vals[good,k],c(.025,.975),type=7)) else c(NA_real_,NA_real_)
   out[[labels[k]]] <- if(H) list(point=round(v,2),ci=round(ci,2),valid=sum(good)) else
     list(point=c(floor(v),floor(v)+1),ci=c(floor(ci[1]),ceiling(ci[2])),valid=sum(good))
 }
 list(status="done",est=out,reasons=as.list(table(err)),early=any(d$A72_st[active]==0&d$A72_tm[active]<600),
      N=N,seed=seed)
}

run()
}
