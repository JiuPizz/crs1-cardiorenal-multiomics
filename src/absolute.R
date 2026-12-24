run=function(d,db,nboot=5000L) {
 stopifnot(db%in%c("mimic","eicu"),identical(names(d),c("cluster","path","r1","A72_st","A72_tm")),all(is.finite(d$cluster)),all(d$path%in%0:3),all(d$r1%in%1:3),all(d$A72_st%in%0:2),all(d$A72_tm>=.05 & d$A72_tm<=600))
 active=d$path>0
 stopifnot(length(unique(d$cluster[active]))>1)
 mx=0
 once=function(ii,check=FALSE) {
   ii=ii[active[ii]]
   f=fresh(d,ii,check)
   if(f$why!="ok")return(list(why=f$why))
   p=d$path[ii];g=d$r1[ii];s=d$A72_st[ii];t=d$A72_tm[ii]
   complete=all(s!=0|t==600)
   risk=function(use){
     stopifnot(sum(use)>=2)
     if(check||!complete){
       a=recAJ(t[use],s[use]);stopifnot(abs(a-aj_cif(t[use],s[use],600))<1e-10)
       if(complete)stopifnot(abs(a-mean(s[use]==1))<1e-10)
       return(a)
     }
     mean(s[use]==1)
   }
   w=tabulate(p,3)/length(p);stopifnot(weightOK(w),max(abs(f$w-w))<1e-12)
   gpair=function(j)c(risk(g==j),sum(w*vapply(1:3,function(k) risk(g==j & p==k),numeric(1))))
   x=100*c(gpair(1),gpair(3))
   diff=x[3:4]-x[1:2];err=max(abs(c(diff,diff[1]-diff[2])-f$est))
   stopifnot(is.finite(err),err<1e-9)
   mx<<-max(mx,err)
   list(why='ok',x=c(x,unname(f$est)))
 }
 pt=once(seq_len(nrow(d)),TRUE)
 if(pt$why!="ok")return(list(status=paste("support",pt$why)))
 rs=make_resampler(nrow(d),d$cluster)
 v=matrix(NA_real_,nboot,7);why=character(nboot)
 for(i in seq_len(nboot)){
   set.seed((if(db=='mimic')6100000L else 6200000L)+i)
   b=once(rs());why[i]=b$why
   if(b$why=='ok')v[i,]=b$x
 }
 valid=why=="ok"
 stopifnot(all(rowSums(is.finite(v))==7*as.integer(valid)))
 if(!any(valid))return(list(status='no valid draws',reasons=as.list(table(why))))
 ci=apply(v[valid,,drop=FALSE],2,quantile,c(.025,.975),type=7,names=FALSE)
 list(status="ok",point=round(pt$x,2),ci=round(ci,2),valid=sum(valid),reasons=as.list(table(why)),max_error=mx)
}
