run=function(z,joint=TRUE,N=5000L,base=9100000L){
 stopifnot(!anyDuplicated(z$i),all(is.finite(z$cluster)),all(z$path%in%1:3),all(z$r1%in%1:3),all(z$A72_st%in%0:2),all(z$A72_tm>=.05&z$A72_tm<=600),all(z$one%in%1:3|is.na(z$one)))
 if(joint)z=z[!is.na(z$one),]
 if(nrow(z)<20||length(unique(z$cluster))<2)return(list(status="insufficient total or clusters"))
 u=transform(z,r1=one)
 one=function(idx,ck=FALSE){
  h=fresh(z,idx,ck);k=if(joint)fresh(u,idx,ck) else h
  if(length(idx))stopifnot(isTRUE(all.equal(h$w,k$w,tolerance=1e-12)))
  if(h$why!="ok"||k$why!="ok")return(list(why=paste(h$why,k$why,sep='/')))
  x=unname(c(h$est,k$est,k$est[3]-h$est[3]))
  stopifnot(all(is.finite(x)),abs(x[1]-x[2]-x[3])<1e-10,abs(x[4]-x[5]-x[6])<1e-10)
  list(why="ok",x=x)
 }
 pt=one(seq_len(nrow(z)),TRUE);if(pt$why!="ok")return(list(status=pt$why))
 rs=make_resampler(nrow(z),z$cluster)
 v=matrix(NA_real_,N,7);why=character(N)
 for(b in seq_len(N)){
  set.seed(base+b);r=one(rs());why[b]=r$why
  if(r$why=="ok")v[b,]=r$x
 }
 good=why=="ok";stopifnot(all(rowSums(is.finite(v))==7*as.integer(good)))
 if(any(good)){
  stopifnot(max(abs(v[good,7]-(v[good,6]-v[good,3])))<1e-10)
  ci=apply(v[good,,drop=FALSE],2,quantile,c(.025,.975),type=7,names=FALSE)
 }else ci=matrix(NA_real_,2,7)
 list(status="done",pt=pt$x,ci=ci,valid=sum(good),reasons=as.list(table(why)))
}

paired_band <- function(r) {
 stopifnot(r$status=="done")
 out=list()
 out$contrasts=setNames(lapply(1:7,function(j){
    a=r$pt[j];ci=r$ci[,j]
    list(band=c(floor(a),floor(a)+1),outer95=if(r$valid>0)c(floor(ci[1]),ceiling(ci[2])) else NULL)
 }),c('four_C','four_S','four_T','one_C','one_S','one_T','delta_T'))
 out$review=if(any(r$pt[c(1,2,3,4,5,6)]<=0))"review direction before release" else "conditional"

out
}
