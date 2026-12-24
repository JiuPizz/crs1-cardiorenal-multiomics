closed_form_posterior_1m <- function(dat, hp, outcome_col) {
  ids <- sort(unique(dat$subj_int))
  tau2 <- if (!is.null(hp$tau2)) hp$tau2 else hp$tau^2
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]
    ok <- !is.na(di[[outcome_col]])
    y <- di[[outcome_col]][ok]; tt <- di$time_12h[ok]; n_i <- length(y)
    V <- matrix(tau2, n_i, n_i) + diag(hp$sigma^2, nrow = n_i)
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(y, hp$beta[g, 1] + hp$beta[g, 2] * tt + hp$beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(hp$pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}

single_marker <- function(d,mo){
stopifnot(identical(names(d),c("i","win","scr","old","D")),!anyDuplicated(d[c("i","win")]))
d <- d[order(d$i,d$win),]
z <- d[is.finite(d$scr),]
keys <- unique(z$i)
par <- mo$frozen_params$creatinine
y <- (pmin(par$winsor_p99,pmax(par$winsor_p01,log(pmax(.05,z$scr))))-par$post_winsor_mean)/par$post_winsor_sd
dd <- data.frame(subj_int=match(z$i,keys),time_12h=z$win/6,y=y)
stopifnot(all(is.finite(dd$y)),length(dd$y)==nrow(z))
prob <- closed_form_posterior_1m(dd,mo$hlme_params,"y")
ordered <- prob[paste0("prob",mo$perm$new_to_old)]
lab <- apply(ordered,1L,which.max)

data.frame(i=keys,one=lab)
}
