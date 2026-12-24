calc_auroc <- function(...) stop("Undefined last-resort AUROC fallback in the historical worker. Stop and review.")
# Activated definitions only from Step05A legacy, engine, a3
T0 <- 600
SEED <- 20261217L
make_resampler <- function(n, cluster = NULL) {
  if (is.null(cluster)) return(function() sample.int(n, n, replace = TRUE))
  ok <- !is.na(cluster)
  uniq <- sort(unique(cluster[ok]))
  idx_by <- split(which(ok), cluster[ok])
  function() unlist(idx_by[as.character(sample(uniq, length(uniq), replace = TRUE))], use.names = FALSE)
}
COV7_NAMES <- c("age_per_10yr", "gender_male", "baseline_ckd_flag", "has_cardiogenic_shock",
                "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0")

prep_covs <- function(df) {
  d <- df
  d$age_per_10yr <- (as.numeric(d$age_years) - 65.0) / 10.0
  d$age_per_10yr[!is.finite(d$age_per_10yr)] <- 0.0
  d$gender_male <- as.numeric(toupper(as.character(d$gender)) == "M")
  d$gender_male[is.na(d$gender_male)] <- 0.0
  d$baseline_ckd_flag <- as.numeric(d$baseline_ckd_flag == 1); d$baseline_ckd_flag[is.na(d$baseline_ckd_flag)] <- 0.0
  d$has_cardiogenic_shock <- as.numeric(d$has_cardiogenic_shock == 1); d$has_cardiogenic_shock[is.na(d$has_cardiogenic_shock)] <- 0.0
  lac <- as.numeric(d$baseline_lactate_imputed)
  med_lac <- median(lac[is.finite(lac)]); if (!is.finite(med_lac)) med_lac <- 2.0
  d$baseline_lactate_imputed <- ifelse(is.finite(lac), lac, med_lac)
  d$lactate_missing_flag <- as.numeric(d$lactate_missing_flag == 1); d$lactate_missing_flag[is.na(d$lactate_missing_flag)] <- 0.0
  sf <- as.numeric(d$non_renal_sofa_w0)
  med_sf <- median(sf[is.finite(sf)]); if (!is.finite(med_sf)) med_sf <- 4.0
  d$non_renal_sofa_w0 <- ifelse(is.finite(sf), sf, med_sf)
  d
}
calc_dca_nb <- function(y, prob, pt) {
  1000.0 * (mean(y == 1L & prob >= pt) - mean(y == 0L & prob >= pt) * pt / (1.0 - pt))
}


calc_harrell_cindex <- function(time_vec, fstatus_vec, lp_vec) {
  ok <- is.finite(time_vec) & is.finite(fstatus_vec) & is.finite(lp_vec)
  tm <- as.numeric(time_vec[ok])
  ev <- as.integer(fstatus_vec[ok] == 1L)
  lp <- as.numeric(lp_vec[ok])
  if (sum(ev) < 2L) return(NA_real_)
  cc <- tryCatch(survival::concordance(survival::Surv(tm, ev) ~ I(-lp)), error = function(e) NULL)
  if (is.null(cc)) calc_auroc(ev, lp) else as.numeric(cc$concordance)
}

# Wolbers et al. (Biostatistics 2009) / Uno IPCW Competing-Risk Subdistribution C-index
calc_uno_fg_ipcw_cindex <- function(time_vec, fstatus_vec, lp_vec, tau = 672.0) {
  ok <- is.finite(time_vec) & is.finite(fstatus_vec) & is.finite(lp_vec)
  tm <- as.numeric(time_vec[ok])
  st <- as.integer(fstatus_vec[ok])
  lp <- as.numeric(lp_vec[ok])
  ev_idx <- which(st == 1L & tm <= tau)
  if (length(ev_idx) < 2L) return(calc_harrell_cindex(tm, st, lp))

  # Kaplan-Meier censoring survival G(t-) where administrative/discharge censoring is `st == 0L`
  cens_ind <- as.integer(st == 0L)
  sf_g <- tryCatch(survival::survfit(survival::Surv(tm, cens_ind) ~ 1), error = function(e) NULL)
  if (is.null(sf_g) || length(sf_g$time) == 0L) {
    g_minus <- rep(1.0, length(tm))
  } else {
    # Left-continuous G(t-): survival strictly prior to t
    g_step <- stats::stepfun(sf_g$time, c(1.0, sf_g$surv), right = TRUE)
    g_minus <- pmax(0.05, as.numeric(g_step(tm - 1e-7)))
  }

  num_sum <- 0.0
  den_sum <- 0.0
  for (i in ev_idx) {
    ti <- tm[i]
    gi <- g_minus[i]
    lpi <- lp[i]
    # Risk-set component 1: event-free past ti (or censored at ti) -> weight 1 / G(ti-)^2
    m1 <- (tm > ti) | (tm == ti & st == 0L)
    # Risk-set component 2: prior competing death (st == 2 & tm <= ti) -> weight 1 / (G(ti-) * G(tj-))
    m2 <- (st == 2L) & (tm <= ti)
    m <- m1 | m2
    m[i] <- FALSE
    if (!any(m)) next
    w <- numeric(length(tm))
    w[m1] <- 1.0 / (gi * gi)
    w[m2] <- 1.0 / (gi * g_minus[m2])
    w[i] <- 0.0
    wm <- w[m]
    lpm <- lp[m]
    den_sum <- den_sum + sum(wm)
    num_sum <- num_sum + sum(wm[lpi > lpm]) + 0.5 * sum(wm[lpi == lpm])
  }
  if (den_sum <= 1e-12) return(calc_harrell_cindex(tm, st, lp))
  num_sum / den_sum
}

RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(SEED)
tol <- 1e-9
kd_lab <- function(x) ifelse(is.finite(x), as.character(as.integer(x)), "not_assessable")
COV5_RT72 <- c("age_per_10yr", "gender_male", "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0")
VARS_RAW_7 <- c(COV7_NAMES, "kd1", "kd2", "kd3", "kd_na", "log_last_scr72", "delta_scr72", "log1p_uo72_rate", "raw_missing")
VARS_RAW_5 <- c(COV5_RT72,  "kd1", "kd2", "kd3", "kd_na", "log_last_scr72", "delta_scr72", "log1p_uo72_rate", "raw_missing")

build_feats72 <- function(d, fz = NULL) {
  kd <- as.numeric(d$kd72s)
  base <- as.numeric(d$base_scr_strict); last <- as.numeric(d$scr72_last); uo <- as.numeric(d$uo72_rate_mean)
  if (is.null(fz)) {
    sm <- function(x, fb) { v <- median(x[is.finite(x)]); if (is.finite(v)) v else fb }
    fz <- list(base = sm(base[base > 0], 1.0), uo = sm(uo[uo >= 0], 0.8))
  }
  bi <- ifelse(is.finite(base) & base > 0, base, fz$base)
  li <- ifelse(is.finite(last) & last > 0, last, bi)
  ui <- ifelse(is.finite(uo), pmax(uo, 0), fz$uo)
  f <- data.frame(
    kd1 = as.numeric(is.finite(kd) & kd == 1), kd2 = as.numeric(is.finite(kd) & kd == 2),
    kd3 = as.numeric(is.finite(kd) & kd == 3), kd_na = as.numeric(!is.finite(kd)),
    log_last_scr72 = log(pmax(li, 0.2)), delta_scr72 = li - bi, log1p_uo72_rate = log1p(ui),
    raw_missing = as.numeric(!is.finite(last) | !is.finite(uo)),
    c2 = as.numeric(d$traj_class == 2L), c3 = as.numeric(d$traj_class == 3L)
  )
  list(f = cbind(f, d[, COV7_NAMES, drop = FALSE]), fz = fz)
}
fit_fg_frozen <- function(f, tm, st, vars) {
  keep <- vapply(vars, function(v) sd(f[[v]], na.rm = TRUE) > 1e-8, logical(1))
  uv <- vars[keep]; X <- as.matrix(f[, uv, drop = FALSE]); mu <- colMeans(X); Xc <- sweep(X, 2, mu)
  fg <- cmprsk::crr(tm, st, Xc, failcode = 1, cencode = 0, maxiter = 100)
  checkFit(fg)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(Xc)))
  idx <- which(pr0[, 1] <= T0); cif0 <- min(max(if (length(idx)) pr0[max(idx), 2] else 1e-5, 1e-5), 0.999)
  list(vars = uv, mu = mu, coef = setNames(as.numeric(fg$coef), uv), cif0 = cif0)
}
predict_frozen <- function(obj, f) {
  X <- sweep(as.matrix(f[, obj$vars, drop = FALSE]), 2, obj$mu)
  lp <- pmin(pmax(as.numeric(X %*% as.numeric(obj$coef)), -10), 10)
  pmin(0.999, pmax(1e-6, 1 - (1 - obj$cif0)^exp(lp)))
}

checkFit <- function(o)stopifnot(isTRUE(o$converged),length(o$coef)>0,all(is.finite(o$coef)))
makeA <- function(x,med=NULL) {
  # Historically prep_covs is run on the full locked database before subsetting.
  if(!is.null(med)){
    for(j in names(med))x[[j]][!is.finite(x[[j]])] <- med[[j]]
  }
  f <- prep_covs(x)
  f$kd_lab <- kd_lab(f$kd72s)
  f <- f[f$rsA72==1,]
  stopifnot(!anyDuplicated(f$rownum),all(f$traj_class %in% 1:3),all(f$A72_st %in% 0:2),all(f$A72_tm>=.05 & f$A72_tm<=600),
            all(f$A72_st!=0 | f$A72_tm==600))
  f
}
medians <- function(d) {
  a <- d[d$rsA72==1,]
  vals <- function(v,f){m <- median(v[is.finite(v)]); if(is.finite(m))m else f}
  list(baseline_lactate_imputed=vals(a$baseline_lactate_imputed,2),non_renal_sofa_w0=vals(a$non_renal_sofa_w0,4))
}
budget <- function(n)max(1L,as.integer(round(.25*n)))
cross <- function(x,k){
  if(k>=length(x))return(FALSE)
  u <- sort(x,decreasing=TRUE,method='radix');u[k]==u[k+1]
}
pick <- function(score,ord,k){
  v <- logical(length(score));v[order(-score,ord,method='radix')[seq_len(k)]] <- TRUE;v
}
rankings <- function(s,b=0){
  n <- nrow(s);k <- budget(n)
  stopifnot(all(is.finite(s)),all(s>=0 & s<=1))
  ties <- apply(s,2,cross,k=k)
  num <- if(any(ties))if(b==0)200L else 10L else 1L
  f <- array(FALSE,c(n,ncol(s),num))
  for(r in seq_len(num)){
    if(any(ties)){
      set.seed(if(b==0)5100000+r else 5300000+100*b+r)
      ord <- sample.int(n)
    }else ord <- seq_len(n)
    for(j in seq_len(ncol(s)))f[,j,r] <- if(!ties[j] && r>1)f[,j,1] else pick(s[,j],ord,k)
  }
  stopifnot(all(colSums(f)==k))
  list(f=f,k=k,ties=ties)
}
capacity <- function(z,y){
  n <- length(y);t <- colSums(z$f*y)
  if(is.null(dim(t)))t <- matrix(t,ncol=1)
  if(dim(z$f)[2]>1)for(j in 2:dim(z$f)[2]){
    g <- z$f[,j,,drop=FALSE]& !z$f[,j-1,,drop=FALSE]
    l <- !z$f[,j,,drop=FALSE]&z$f[,j-1,,drop=FALSE]
    stopifnot(all(colSums(g)==colSums(l)),all(t[j,]-t[j-1,]==as.numeric(colSums((g-l)*y))))
  }
  rowMeans(t)*1000/n
}
newcov <- function(x,med=NULL,predictOnly=FALSE){
  stopifnot(all(is.na(x$orig_lac)==(x$lactate_missing_flag==1)))
  x$baseline_lactate_imputed <- x$orig_lac
  if(is.null(med))med <- medians(x)
  if(predictOnly){
    for(j in names(med))x[[j]][!is.finite(x[[j]])] <- med[[j]]
    a <- prep_covs(x);a$kd_lab <- kd_lab(a$kd72s)
    return(list(d=a,med=med))
  }
  list(d=makeA(x,med),med=med)
}
armcheck <- function(f,vars,st){
  x <- as.matrix(f[,vars,drop=FALSE]);stopifnot(all(is.finite(x)))
  active <- apply(x,2,sd)>1e-8
  X <- x[,active,drop=FALSE]
  rank <- if(any(active))qr(sweep(X,2,colMeans(X)),tol=1e-9)$rank else 0
  zero <- function(x)length(unique(x))==2&&length(unique(x[st==1]))<2
  list(cols=length(vars),df=sum(active),rank=rank,dropped=paste(vars[!active],collapse=" "),
       deficient=rank<sum(active),zero=!any(st==1)||any(vapply(as.data.frame(X),zero,TRUE)))
}
unseen <- function(f,g,vars) any(vapply(vars,function(k){
  lev <- unique(f[[k]])
  length(lev)<=2 && any(!g[[k]]%in%lev)
},TRUE))
guardFit <- function(f,tm,st,vars){
  warn <- FALSE
  fit0 <- tryCatch(withCallingHandlers(fit_fg_frozen(f,tm,st,vars),warning=function(w){
    warn <<- TRUE;invokeRestart("muffleWarning")
  }),error=function(e)NULL)
  list(obj=fit0,warning=warn)
}
risk <- function(o,f){
  lp <- as.numeric(sweep(as.matrix(f[,o$vars,drop=FALSE]),2,o$mu)%*%as.numeric(o$coef))
  p <- predict_frozen(o,f)
  stopifnot(all(is.finite(lp)),all(is.finite(p)))
  list(lp=pmin(10,pmax(-10,lp)),prob=p)
}
slope <- function(y,p){
  if(length(unique(y))<2||length(unique(p))<2)return(NA_real_)
  L <- qlogis(pmin(.999,pmax(1e-5,p)))
  g <- tryCatch(suppressWarnings(glm(y~L,family=binomial())),error=function(e)NULL)
  if(is.null(g)||!isTRUE(g$converged))return(NA_real_)
  z <- unname(coef(g)[2]);if(is.finite(z)&&abs(z)<=20)z else NA_real_
}
constLoss <- function(y)mean(y)*(1-mean(y))
metrics <- function(t,st,p,l,cap){
  y <- as.numeric(st==1)
  u <- if(sum(y)>=2 && sum(1-y)>=2) calc_uno_fg_ipcw_cindex(t,st,l,T0) else NA_real_
  loss <- mean((y-p)^2)
  c(C=u,Brier=loss,OE=if(sum(p)>1e-8)sum(y)/sum(p) else NA_real_,slope=slope(y,p),
    NB5=calc_dca_nb(y,p,.05),NB10=calc_dca_nb(y,p,.1),NB15=calc_dca_nb(y,p,.15),TP=unname(cap),
    meanRisk=mean(p)*100,expected=sum(p),vsConst=loss-constLoss(y))
}

B <- 1000L
mock <- FALSE
spec <- list(P=VARS_RAW_5,R=c(VARS_RAW_5,"r2","r3"),Q=c(VARS_RAW_5,"c2","c3"),T=c(VARS_RAW_5,"r2","r3","c2","c3"))
pairs5 <- list(c("T","R"),c("R","P"),c("Q","P"),c("T","Q"),c("R","Q"))
key <- function(v)paste(v,collapse="-")
supports <- function(m,g){
 t <- table(factor(m,levels=g),factor(stTrain==1,levels=c(FALSE,TRUE)))
 list(absent=any(rowSums(t)==0),sep=any(rowSums(t)>0&t[,2]==0),low=any(t[,2]>0&t[,2]<10))
}
fit4 <- function(m,ext){
 use <- function(x)x$rsA72==1 & x$route<=3
 m <- m[use(m),];ext <- ext[use(ext),]
 stopifnot(all(m$traj_class%in%1:3),all(ext$traj_class%in%1:3))
 a <- newcov(m); d <- a$d;ext <- newcov(ext,a$med,TRUE)$d
 fm <- build_feats72(d)
 add <- function(d,f){
  stopifnot(all((d$kd_lab=="3")==(d$route%in%1:3)),all(d$path==d$route))
  f$r2 <- as.numeric(d$route==2); f$r3 <- as.numeric(d$route==3)
  f
 }
 f <- add(d,fm$f);g <- add(ext,build_feats72(ext,fm$fz)$f)
 stopifnot(identical(d$rownum,m$rownum))
 target <- ext$kd_lab=="3"
 g <- g[target,,drop=FALSE];te <- ext[target,]
 stTrain <- d$A72_st
 sp <- supports;environment(sp) <- environment()
 path <- sp(d$route,1:3);cl <- sp(d$traj_class,1:3);st <- sp(d$kd_lab,c("0","1","2","3","not_assessable"))
 diag <- list();frozen <- list()
 for(n in names(spec)){
  v <- spec[[n]]; r <- armcheck(f,v,stTrain)
  route <- "r2"%in%v;traj <- "c2"%in%v
  r$unseen <- unseen(f,g,v)||(route&&any(!te$route%in%d$route))||(traj&&any(!te$traj_class%in%d$traj_class))
  r$low <- st$low||(route&&path$low)||(traj&&cl$low)
  r$sep <- st$sep||r$zero||(route&&path$sep)||(traj&&cl$sep)
  r$warning <- FALSE;r$attempt <- FALSE
  r$why <- if(!any(stTrain==1))"无事件" else if((route&&path$absent)||(traj&&cl$absent))"缺类" else if(r$deficient)"缺秩" else if(r$sep)"非空水平无事件" else if(r$unseen)"域外类别" else "可估"
  if(r$why=="可估"){
    u <- guardFit(f,d$A72_tm,stTrain,v);r$warning <- u$warning;r$attempt <- TRUE
    if(is.null(u$obj))r$why <- "拟合失败或未收敛" else frozen[[n]] <- u$obj
  }
  diag[[n]] <- r
 }
 for(o in frozen)stopifnot(all(abs(o$mu-colMeans(as.matrix(f[,o$vars,drop=FALSE])))<1e-12))
 list(diag=diag,pr=lapply(frozen,risk,f=g),ids=te$rownum,path=path,cl=cl,stage=st)
}
compareCap <- function(z,y){
 vals <- capacity(z,y)
 if(dim(z$f)[2]>=2)for(two in combn(seq_len(dim(z$f)[2]),2,simplify=FALSE)){
  l <- z$f[,two[1],,drop=FALSE];r <- z$f[,two[2],,drop=FALSE]
  a <- colSums(l&r);b <- colSums(l&!r);c <- colSums(!l&r);d <- colSums(!l&!r)
  stopifnot(all(a+b==z$k),all(a+c==z$k),all(a+b+c+d==length(y)),
    all(colSums(y*(l-r))==colSums(y*(l&!r))-colSums(y*(!l&r))),
    abs(vals[two[1]]-vals[two[2]]-mean(colSums(y*(l-r)))*1000/length(y))<1e-9)
 }
 vals
}
diff5 <- function(m){
 for(v in pairs5)if(all(v%in%names(m)))m[[key(v)]] <- m[[v[1]]]-m[[v[2]]]
 if(all(names(spec)%in%names(m))){
  check <- function(a,b,c)stopifnot(all(abs(m[[a]]+m[[b]]-m[[c]])<1e-9,na.rm=TRUE))
  check('T-R','R-Q','T-Q');check('R-Q','Q-P','R-P')
  stopifnot(all(abs(m[['T-R']]+m[['R-P']]-m[['T-Q']]-m[['Q-P']])<1e-9,na.rm=TRUE))
 }
 m
}
evaluate4 <- function(obj,u){
 d <- u[match(obj$ids,u$rownum),]
 stopifnot(identical(d$rownum,obj$ids),all(d$path%in%1:3),all(d$rsA72==1),all(d$A72_tm>=.05&d$A72_tm<=600),
    all(d$A72_st%in%0:2),all(d$A72_st!=0 | d$A72_tm==600),all(is.finite(d$hospitalid)),!anyDuplicated(d$rownum))
 n <- nrow(d); nh <- length(unique(d$hospitalid));events <- sum(d$A72_st==1)

 if(!length(obj$pr))return(list())
 pr <- obj$pr;s <- do.call(cbind,lapply(pr,'[[','prob'));lp <- do.call(cbind,lapply(pr,'[[','lp'))
 stopifnot(nrow(s)==n,nrow(lp)==n)
 rs <- make_resampler(n,d$hospitalid)
 once <- function(i,b){
  force(i);z <- rankings(s[i,,drop=FALSE],b)
  st <- d$A72_st[i];y <- as.numeric(st==1)
  cap <- compareCap(z,y)
  m <- lapply(seq_along(pr),function(j)metrics(d$A72_tm[i],st,s[i,j],lp[i,j],cap[j])[1:9])
  names(m) <- names(pr)
  unlist(diff5(m))
 }
 pt <- once(seq_len(n),0)
 bt <- vapply(1:B,function(b){set.seed(6300000L+b);ii <- rs();once(ii,b)},pt)
 out <- lapply(seq_along(pt),function(j){
  nm <- names(pt)[j];k <- sub(".*[.]","",nm)
  v <- bt[j,];ok <- is.finite(v);q <- if(sum(ok)>=10&&is.finite(pt[j]))unname(quantile(v[ok],c(.025,.975),type=7)) else c(NA,NA)
  common <- if(length(pr)==4)sum(colSums(is.finite(bt[paste0(names(spec),".",k),,drop=FALSE]))==4) else NA
  wt <- pt[j];dis <- "公开"
  if(k=="TP"&&!mock){
    if(grepl("-",nm)){
      wt <- if(abs(wt)<1e-10)"0" else if(wt>0)"正向" else "负向"
      q <- c(floor(q[1]/5)*5,ceiling(q[2]/5)*5);dis <- "方向及区间外扩"
    }else{wt <- "受保护";q <- c(NA,NA);dis <- "受保护"}
  }
  list(value=unname(wt),ci=q,valid=sum(ok),common=common,dis=dis)
 })
 names(out) <- names(pt)
 list(metrics=out,n=n,k=budget(n),events=events,nh=nh,B=B,validAll=sum(colSums(is.finite(bt))==nrow(bt)),
    common4=length(pr)==4,ties=any(rankings(s)$ties),anchor=NA)
}
