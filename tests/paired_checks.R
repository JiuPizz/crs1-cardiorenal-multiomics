checks=function(){
 tests=character()
 ok=function(n,c){stopifnot(isTRUE(c));tests<<-c(tests,n)}
 t=expand.grid(r1=1:3,path=1:3,cluster=1:40)
 t$i=seq_len(nrow(t));t$one=t$r1;t$A72_st=ifelse(t$i%%7==0,1,2);t$A72_tm=ifelse(t$i%%3==0,600,20)
 r=run(t,N=80L);ok("identical labels 80",r$valid==80&&all(r$ci[,7]==0)&&r$pt[7]==0)
 ok("missing pathway",run(subset(t,path!=1),N=2)$status=="absent/absent")
 ok("missing support only in second",run(transform(t,one=ifelse(path==2&one==3,2,one)),N=2)$status=="ok/group")
 ok("duplicate key blocked",inherits(try(run(rbind(t,t[1,]),N=1),silent=TRUE),"try-error"))
 set.seed(6);i=make_resampler(nrow(t),t$cluster)()
 ok("whole hospitals and repeated selection",any(table(t$cluster[i])>9)&&all(table(t$cluster[i])%%9==0)&&length(i)==360)
 ok("zero event hospitals",run(transform(t,A72_st=2),N=9)$valid==9)
 u=t;u$one[u$path==1&u$r1==3&u$cluster>3]=1
 u$A72_st=ifelse(u$path==1&u$r1==3&u$cluster>3,1,2)
 r=run(u,N=200);ok("joint failure counted",r$valid<200&&r$valid>0&&sum(unlist(r$reasons))==200)
 ok("signed paired subtraction",r$pt[7]==r$pt[6]-r$pt[3]&&abs(r$pt[7])>1e-4)
 ok("paired percentiles",r$ci[1,7]<=r$ci[2,7])
 u$one[u$path==2&u$r1==2]=NA
 zz=u[!is.na(u$one),]
 ok("shared complete cases",identical(run(zz,N=50),run(u,N=50)))
 w=fresh(zz,seq_len(nrow(zz)),TRUE)$w
 ok("recovery in denominator",isTRUE(all.equal(w,as.numeric(table(zz$path))/nrow(zz)))&&length(unique(round(w,3)))>1)
 ok("censoring and competing event recursion",abs(recAJ(c(1,2,3,4),c(0,1,2,1))-2/3)<1e-10)
 ok("ties at horizon",abs(recAJ(c(600,600,600),c(0,1,2))-1/3)<1e-10)
 t$cluster=t$i;ok("person bootstrap",run(t,N=80,base=9200000L)$valid==80)
 tests
}
