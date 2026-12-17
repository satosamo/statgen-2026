################
## EXAMPLE CHECK
################

## check if fitter are working properly
## before running RQ1_run

source("../R/separation.R")
source("../R/simulation.R")

## 10 peptides, 3 samples: no separation, quasi- and perfect separation
Y <- rbind(none = c(2,3,1,7,8,6), quasi = c(0,0,0,4,6,5), complete = c(0,0,0,10,10,10))
n <- rep(10, 3)
X <- model.matrix(~ factor(rep(c("A","B"), each = 3))); colnames(X) <- c("(Intercept)", "groupB")
all_f <- c(fitters, firth_irls = fit_brglm)
for (m in names(all_f)) {
  fits <- lapply(1:3, function(i) all_f[[m]](Y[i, ], n[i], X))
  r <- test_contrast(fits, c(0, 1)); rownames(r) <- rownames(Y)
  cat("\n==", m, "\n"); print(round(r, 4))
}
for (i in 1:3) { cat("\n== logistf", rownames(Y)[i], "\n"); print(test_logistf(Y[i, ], n[i], X)) }

## invariance: same hyptohesis, 4 contrasts
set.seed(2) ## SET SEED
d <- simulate_dataset(300, 5, rep(10, 300), c(rnorm(200), rep(-10, 100)),
                      c(rep(0, 200), rep(10, 100)), 1, 0)
g <- factor(rep(c("A","B"), each = 5))
codings <- list(
  refA  = list(X = model.matrix(~ g), L = c(0, 1)), # A is reference
  refB  = list(X = model.matrix(~ relevel(g, "B")), L = c(0, -1)), # B is reference
  sum   = list(X = model.matrix(~ g, contrasts.arg = list(g = "contr.sum")), L = c(0, -2)),
  means = list(X = model.matrix(~ 0 + g), L = c(-1, 1)))
## calculate p-vals
pv <- function(m, cd) test_contrast(lapply(1:300, function(i)
  fitters[[m]](d$y[i, ], d$n[i], cd$X)), cd$L)$p
## biggest variance of p-val in A ref
inv <- t(sapply(names(fitters), function(m) {
  ref <- pv(m, codings$refA)
  sapply(codings[-1], function(cd) max(abs(pv(m, cd) - ref), na.rm = TRUE))
}))
plr <- sapply(codings[1:3], function(cd) sapply(seq(1, 300, 5), function(i)
  test_logistf(d$y[i, ], d$n[i], cd$X)$p))
inv <- rbind(inv, logistf = c(apply(abs(plr[, -1] - plr[, 1]), 2, max), NA))
cat("\nmax |p - p(refA)|\n"); print(signif(inv, 2))
write.csv(signif(inv, 3), "../results/invariance.csv")