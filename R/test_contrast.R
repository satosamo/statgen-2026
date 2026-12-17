test_contrast <- function(fits, L, bound = TRUE) {
  disp <- sapply(fits, `[[`, "dispersion")
  df   <- sapply(fits, `[[`, "df")
  ok   <- is.finite(disp) & df > 0
  sq   <- limma::squeezeVar(disp[ok], df[ok], legacy = FALSE)
  vpost <- dfpost <- rep(NA_real_, length(fits))
  vpost[ok]  <- sq$var.post
  dfpost[ok] <- sq$df.prior + df[ok]
  if (bound) {
    hit <- which(vpost < 1)
    vpost[hit] <- 1; dfpost[hit] <- Inf
  }
  est <- sapply(fits, function(f) sum(L * f$coef))
  se  <- sqrt(sapply(fits, function(f) drop(t(L) %*% f$vcov %*% L))) *
    sqrt(vpost)
  t   <- est / se
  data.frame(est, se, df = dfpost, t, p = 2 * pt(-abs(t), dfpost))
}
