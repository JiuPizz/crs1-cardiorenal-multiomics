inner <- function(z,i) i[z$j[i]==1]
paired <- function(z,i,w0,verify=FALSE,ji=inner(z,i)) {
  stopifnot(identical(ji,inner(z,i)))
  d <- evaluate(z,i,verify); j <- evaluate(z,ji,verify)
  sd <- standard(d,d$w); sj <- standard(j,d$w); so <- standard(j,j$w)
  fd <- standard(d,w0); fj <- standard(j,w0)
  cd <- d$C; cj <- j$C
  v <- c(CD=cd,SD=sd,TD=cd-sd,CJ=cj,SJD=sj,TJD=cj-sj,SJJ=so,TJJ=cj-so,
         dC=cj-cd,dTD=(cj-sj)-(cd-sd),dTJ=(cj-so)-(cd-sd),L=sj-sd,W=so-sj,G=so-sd,
         SD0=fd,TD0=cd-fd,SJ0=fj,TJ0=cj-fj,L0=fj-fd,W0=so-fj,G0=so-fd,
         dT0=(cj-fj)-(cd-fd),dTJ0=(cj-so)-(cd-fd))
  eq <- function(a,b) if(is.finite(a)&&is.finite(b))stopifnot(same(a,b))
  eq(v['G'],v['L']+v['W']);eq(v['dTJ'],v['dC']-v['G']);eq(v['dTD'],v['dC']-v['L'])
  eq(v['G0'],v['L0']+v['W0']);eq(v['dTJ0'],v['dC']-v['G0']);eq(v['dT0'],v['dC']-v['L0'])
  list(v=v,d=d$reason,j=j$reason,zd=d$zero,zj=j$zero)
}
