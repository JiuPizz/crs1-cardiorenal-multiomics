# Stand-alone, deterministic toy example. Each synthetic cluster has three pathways.
# A risk difference can change after reweighting despite nonzero support everywhere.
e <- new.env()
sys.source("src/risk.R",e)
sys.source("src/sensitivity.R",e)
z <- expand.grid(cluster=1:20,path=1:3,r1=1:3)
n <- with(z,ifelse((r1==1 & path==1)|(r1==3 & path==3),4L,1L))
d <- z[rep(seq_len(nrow(z)),n),]
d$A72_st <- with(d,ifelse(cluster<=path*2,1L,2L))
d$A72_tm <- 30
q <- e$sensitivity(d,"eicu",c(1,1,1),N=100L)
stopifnot(q$est$C$point==10,q$est$S$point==0,q$est$T$point==10,
          all(q$est$S$ci==0),q$est$T$valid==100)
cat("Synthetic demonstration only. Units are percentage points.\n")
print(vapply(q$est,function(x)x$point,numeric(1)))
