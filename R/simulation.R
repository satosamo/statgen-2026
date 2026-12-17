simulate_dataset <- function(nProt, nPerGroup, npep, alpha, beta,
                             sdPep, sdSample) {
  x <- rep(0:1, each = nPerGroup)
  u <- rnorm(length(x), 0, sdSample)
  y <- t(sapply(seq_len(nProt), function(i) {
    b   <- rnorm(npep[i], 0, sdPep)
    eta <- outer(alpha[i] + b, beta[i] * x + u, "+")
    colSums(matrix(rbinom(length(eta), 1, plogis(eta)), nrow = npep[i]))
  }))
  list(y = y, n = npep, x = x, truth = beta != 0)
}