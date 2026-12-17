## y: counts per sample, n: number of peptides, X: design matrix
fit_baseline <- function(y, n, X, priorCount = 0.1) {
  f <- suppressWarnings(
    glm.fit(X, cbind(y, n - y) + priorCount, family = binomial())
  )
  W <- f$weights
  list(
    coef       = f$coefficients,
    vcov       = solve(crossprod(X * sqrt(W))),   # (X'WX)^-1
    dispersion = f$deviance / f$df.residual,      # deviance-based, as msqrob2
    df         = f$df.residual
  )
}