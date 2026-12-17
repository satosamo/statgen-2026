#########
## SET UP
#########

root <- "/home/kati/Documents/01_UNI/First/Winter/03_SG/01_Project/statgen-2026/R"
setwd(root)

library(msqrob2)
library(QFeatures)
library(limma)
library(arm)
library(brglm2)
library(logistf)
library(lme4)
source("baseline.R")
source("test_contrast.R")
source("simulation.R")

############
## FUNCTIONS
############

## common return format; deviance-based dispersion as in the baseline
# helper function: format result for test_contrast()
as_fit <- function(coef, vcov, deviance, df) {
  list(coef = coef, vcov = vcov, deviance = deviance,
       dispersion = deviance / df, df = df)
}

## bayesglm: Cauchy prior; vcov is the approximate posterior covariance
# scaled = T: prior is adjusted to variables
fit_bayes <- function(y, n, X, scaled = TRUE) {
  f <- suppressWarnings(
    # fit binominal glm
    arm::bayesglm.fit(X, cbind(y, n - y), family = binomial(),
                      prior.scale = 2.5, # for group effect
                      prior.df = 1, # prior.df = 1: cauchy-prior
                      prior.scale.for.intercept = 10, scaled = scaled))
  # get data in suitable format
  # chol2inv(): Covariance + prior
  as_fit(f$coefficients, chol2inv(qr.R(f$qr)), f$deviance,
         nrow(X) - ncol(X))
}

## Firth / bias reduction with brglm2
fit_brglm <- function(y, n, X, type = "MPL_Jeffreys") {
  # prevent second intercept with ~ X - 1
  f <- glm(cbind(y, n - y) ~ X - 1, family = binomial(),
           # brglmFit = Firth
           method = brglm2::brglmFit, type = type)
  as_fit(coef(f), vcov(f), f$deviance, f$df.residual)
}

## logistf: penalised LR test + profile interval for coefficient k
## (dispersion fixed at 1, no empirical Bayes: a separate pipeline method)
# accepts 0/1 data only
test_logistf <- function(y, n, X, k = 2) {
  m <- nrow(X)
  # weighted y -> resp= 1, n - y -> resp = 0
  d <- data.frame(resp = rep(c(1, 0), each = m), w = c(y, n - y))
  # adjust design matrix, remove intercept
  d <- cbind(d, rbind(X, X)[, -1, drop = FALSE])
  # remove values with weight = 0
  d <- d[d$w > 0, ]
  # reformulate() -> resp ~ conditionB
  f <- logistf::logistf(reformulate(sprintf("`%s`", colnames(X)[-1]), "resp"),
                        data = d, weights = w)
  data.frame(est = unname(f$coefficients[k]),
             se = sqrt(f$var[k, k]),
             p = unname(f$prob[k]),
             lower = unname(f$ci.lower[k]),
             upper = unname(f$ci.upper[k]))
}

## LR (quasi-F) test for fit_baseline-type and bayesglm fitters:
## drop column k, scale the deviance difference by the moderated dispersion
test_lrt <- function(Y, n, X, fitter, k = 2, bound = TRUE) {
  # with or without group effect
  dev <- function(f) if (is.null(f$deviance)) f$dispersion * f$df else f$deviance
  # calculate deviance
  full <- lapply(seq_len(nrow(Y)), function(i) fitter(Y[i, ], n[i], X))
  red  <- lapply(seq_len(nrow(Y)), function(i) # model without k
    fitter(Y[i, ], n[i], X[, -k, drop = FALSE]))
  disp <- sapply(full, `[[`, "dispersion")
  df   <- sapply(full, `[[`, "df")
  ok   <- is.finite(disp) & df > 0 # valid values
  # eBayes
  sq   <- limma::squeezeVar(disp[ok], df[ok], legacy = FALSE)
  vpost <- dfpost <- rep(NA_real_, length(full))
  vpost[ok]  <- sq$var.post
  dfpost[ok] <- sq$df.prior + df[ok]
  # set < 1 values to 1
  if (bound) {
    hit <- which(vpost < 1)
    vpost[hit] <- 1; dfpost[hit] <- Inf
  }
  # improve deviance with group effect
  stat <- pmax(sapply(red, dev) - sapply(full, dev), 0) / vpost
  data.frame(stat, df = dfpost, p = pf(stat, 1, dfpost, lower.tail = FALSE))
}

##############
## Simulations
##############

## hand-made examples (3 vs 3, n = 10)
Y <- rbind(none     = c(2, 3, 1, 7, 8, 6),
           quasi    = c(0, 0, 0, 4, 6, 5),
           complete = c(0, 0, 0, 10, 10, 10))
n <- rep(10, nrow(Y))
X <- model.matrix(~ factor(rep(c("A", "B"), each = 3)))
colnames(X) <- c("(Intercept)", "groupB")

## list with all tests
fitters <- list(
  pc0.01     = function(y, n, X) fit_baseline(y, n, X, priorCount = 0.01),
  pc0.1      = function(y, n, X) fit_baseline(y, n, X, priorCount = 0.1),
  pc0.5      = function(y, n, X) fit_baseline(y, n, X, priorCount = 0.5),
  bayes      = function(y, n, X) fit_bayes(y, n, X, scaled = TRUE),
  bayes_raw  = function(y, n, X) fit_bayes(y, n, X, scaled = FALSE),
  firth_MPL  = function(y, n, X) fit_brglm(y, n, X, "MPL_Jeffreys"),
  firth_mean = function(y, n, X) fit_brglm(y, n, X, "AS_mean")
)

## Wald tests
for (m in names(fitters)) {
  fits <- lapply(seq_len(nrow(Y)), function(i) fitters[[m]](Y[i, ], n[i], X))
  cat("\n==", m, "\n")
  res <- test_contrast(fits, L = c(0, 1))
  rownames(res) <- rownames(Y)
  print(res)
}

## penalised LR tests
for (i in seq_len(nrow(Y))) {
  cat("\n== logistf:", rownames(Y)[i], "\n")
  print(test_logistf(Y[i, ], n[i], X))
}