# Fresh synthetic fixtures only. Run in a clean process at the distribution root.
stopifnot(getRversion() >= "4.0.0")
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(cmprsk))
suppressPackageStartupMessages(library(lcmm))
load_code <- function(name) {
  x <- new.env(parent=globalenv())
  sys.source("src/risk.R",x)
  sys.source(file.path("src",paste0(name,".R")),x)
  x
}
risk <- load_code("sensitivity")
cap <- load_code("capacity")
pred <- load_code("prediction")
panel <- load_code("panel")
search <- load_code("search")
stopifnot(is.function(search$run_multlcmm_tier))
set.seed(73)
d <- expand.grid(cluster=1:23,path=1:3,r1=1:3)
d <- d[!(d$r1==1 & d$path==2 & d$cluster<10),]
d <- d[!(d$r1==3 & d$path==1 & d$cluster<=12),]
d <- d[!(d$r1==2 & d$path==3 & d$cluster<=4),]
d$A72_st <- ifelse((d$cluster+2*d$path)%%(4+d$r1)==0,1,2)
d$A72_tm <- 5
rate <- function(x) mean(x$A72_st==1)
difference <- function(x) 100*(rate(subset(x,r1==3))-rate(subset(x,r1==1)))
strata <- vapply(split(d,d$path),difference,0)
std <- function(x) sum(strata*tabulate(x$path,3)/nrow(x))
C <- difference(d)
S <- std(d)
Tdiff <- C-S
z <- risk$fresh(d,seq_len(nrow(d)),TRUE)
stopifnot(max(abs(z$est-c(C,S,Tdiff)))<1e-9)
z <- risk$sensitivity(d,"eicu",c(5,3,2),N=60L)
target <- c(C,S,Tdiff,C-sum(strata*c(.5,.3,.2)),
            C-std(subset(d,r1==1)),C-std(subset(d,r1==3)))
stopifnot(max(abs(vapply(z$est,function(i)i$point,0)-round(target,2)))<1e-9)
stopifnot(abs(Tdiff-(round(C,2)-round(S,2)))>1e-6)
cat("PASS direct arithmetic, four weights and unrounded reduction\n")
scores <- matrix(rep(c(rep(.7,30),rep(.1,50)),4),ncol=4)
zz <- cap$locks(scores)
stopifnot(all(zz$hits),all(apply(zz$f,c(2,3),sum)==20),identical(zz,cap$locks(scores)))
stopifnot(all(cap$tally(zz,rep(c(NA,36),40))[,1]==0))
cat("PASS fixed capacity with tied scores and reproducible ordering\n")
set.seed(277)
df <- expand.grid(cohort_stay_id=1:42,window_idx=0:5)
n <- nrow(df)
df <- transform(df,scr_mg_dl=runif(n,.5,3),urine_output_ml=runif(n,0,800),
                net_fluid_balance_ml=rnorm(n)*300,map_mmhg=runif(n,52,99))
g <- panel$preprocess_longitudinal_panel(df)
again <- panel$preprocess_longitudinal_panel(df,g$frozen_params)
stopifnot(nrow(g$data)==n,isTRUE(all.equal(g$data,again$data)))
cat("PASS synthetic four-marker preprocessing and reuse of transformations\n")
fake <- function(n) {
  k <- sample(0:3,n,TRUE)
  y <- sample(c(1,2),n,TRUE)
  route <- ifelse(k==3,sample(1:3,n,TRUE),0)
  data.frame(rownum=seq_len(n),hospitalid=rep(1:40,length.out=n),age_years=runif(n,30,90),
    gender=sample(c("M","F"),n,TRUE),baseline_ckd_flag=rbinom(n,1,.25),
    has_cardiogenic_shock=rbinom(n,1,.4),non_renal_sofa_w0=sample(1:12,n,TRUE),
    orig_lac=runif(n,.8,6),lactate_missing_flag=0,base_scr_strict=runif(n,.6,2),
    scr72_last=runif(n,.7,4),uo72_rate_mean=runif(n,.1,1.9),rsA72=1,kd72s=k,
    path=route,route=route,traj_class=sample(1:3,n,TRUE),A72_st=y,A72_tm=runif(n,1,599))
}
set.seed(154)
development <- fake(480)
external <- fake(400)
mm <- pred$fit4(development,external)
stopifnot(length(mm$pr)==4)
pred$B <- 16L
est <- pred$evaluate4(mm,external)
stopifnot(est$B==16L,est$n==sum(external$kd72s==3),est$common4)
stopifnot(all(vapply(est$metrics[paste0(c("P","Q","R","T"),".TP")],
                     function(x) !is.numeric(x$value),TRUE)))
cat("PASS four synthetic Fine-Gray fits, paired evaluation, calibration and masking\n")
