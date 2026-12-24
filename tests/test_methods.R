# Run from the candidate root. No reads other than the release sources.
stopifnot(getRversion() >= "4.0.0")
options(warn=2)
ROOT <- "src"
load_method <- function(n) {
  z <- new.env(parent=globalenv())
  sys.source(file.path(ROOT,"risk.R"), z)
  sys.source(file.path(ROOT,paste0(n,".R")), z)
  z
}
a <- load_method("absolute")
p <- load_method("paired")
s <- load_method("sensitivity")
o <- load_method("observation")
h <- load_method("paired_hv")
w <- load_method("screen06")
b <- load_method("capacity")
m <- load_method("prediction")
l <- load_method("single_marker")
sys.source(file.path("tests","paired_checks.R"),p)
checks <- p$checks()
stopifnot(length(checks)>=14L)
cat("PASS paired identity and support suite,",length(checks),"checks\n")
# Each artificial cluster has all combinations. No external data or model.
d <- expand.grid(cluster=1:30,path=0:3,r1=1:3)
d$A72_st <- ifelse((seq_len(nrow(d))*13)%%7==1,1,2)
d$A72_tm <- as.numeric(seq_len(nrow(d))%%50+1)
z <- a$run(d,"eicu",80L)
stopifnot(z$valid==80,z$max_error<1e-9)
stopifnot(a$run(subset(d,path!=3),"eicu",1)$status=="support absent")
stopifnot(a$run(subset(d,r1!=3|path!=1),"mimic",2)$status=="support group")
stopifnot(all(a$run(transform(d,A72_st=2),"eicu",5)$point==0))
for(db in c("eicu","mimic")) {
 x <- d
 if(db=="mimic") x$cluster <- seq_len(nrow(x))
 r <- a$run(x,db,100)
 y <- s$sensitivity(x,db,c(2,3,5),N=100)
 stopifnot(y$status=="done",length(y$est)==6,r$valid==y$est$T$valid)
 for(k in 1:3) stopifnot(r$point[4+k]==y$est[[k]]$point,all(r$ci[,4+k]==y$est[[k]]$ci))
 x$A72_st[seq(1,nrow(x),5)] <- 0
 stopifnot(a$run(x,db,10)$max_error<1e-9)
}
cat("PASS X01, cross-check against the four-reference estimator, censoring and support\n")
u <- subset(d,path>0)
u$i <- seq_len(nrow(u))
u$one <- u$r1
u$one[u$path==1 & u$r1==3 & u$cluster>5] <- 1
r <- p$run(u,N=120)
z <- p$paired_band(r)$contrasts$delta_T
stopifnot(r$pt[7]==r$pt[6]-r$pt[3],z$band[1]<=r$pt[7],r$pt[7]<z$band[2],
          z$outer95[1]<=r$ci[1,7],z$outer95[2]>=r$ci[2,7])
q <- transform(u,traj_class=r1,j=1)
idx <- seq_len(nrow(q))
obs <- o$paired(q,idx,c(.2,.3,.5),TRUE)
stopifnot(abs(obs$v[["dTJ"]])<1e-10)
v <- transform(q,rsA72=1,rownum=i,grp=i,hospitalid=cluster)
pair <- h$pairframe(v,v,FALSE)
stopifnot(h$one(pair,idx,TRUE)$est[["deltaT"]]==0)
x <- transform(u,version=0,rownum=i)[c("version","rownum","cluster","path","r1","A72_st","A72_tm")]
r <- w$screen06(rbind(x,transform(x,version=1)),"eicu","W",25)
stopifnot(r$pair$valid==25,all(r$pair$ci==0),all(r$change==0))
cat("PASS X02 direction and outward rounding, paired observation, H/V and screening\n")
scores <- matrix(rep(seq(.1,.9,length.out=80),4),ncol=4)
stopifnot(b$budget(650)==162,b$budget(716)==179,b$locks(scores)$k==20,
          all(b$tally(b$locks(scores),rep(c(NA,36),40))[,1]==0))
stopifnot(m$budget(650)==162, m$constLoss(c(0,1))==.25,
          m$calc_uno_fg_ipcw_cindex(1:4,c(1,1,2,2),4:1,600)==1)
# Artificial equal priors and identical curves for a numerical identity only.
hp <- list(tau2=1,sigma=1,pri=rep(1/3,3),beta=matrix(0,3,3))
post <- l$closed_form_posterior_1m(data.frame(subj_int=1,time_12h=0,y=0),hp,"y")
stopifnot(abs(post$prob1-1/3)<1e-10)
cat("PASS fixed capacity, concordance and synthetic single-marker posterior. No fitting.\n")
