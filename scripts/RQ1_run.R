##################################
## evaluate methods in simulations
##################################

source("../R/separation.R")
#source("../R/foundation.R")
source("../R/simulation.R")


## 3 x 5 x 4 x 2 combinations
grid <- expand.grid(m = c(3, 5, 10), # samples per group
                    npep = c(1, 2, 5, 10, 30), # peptide per protein
                    sdPep = c(0, 1, 3), # difference btw peptides
                    sdSample = c(0, 0.5)) # difference btw samples
NP <- 1000
type <- rep(c("null", "moderate", "onoff"), c(700, 150, 150))

run_cell <- function(k) {
  g <- grid[k, ]
  set.seed(1000 + k)  ## SET SEED
  alpha <- runif(NP, -4, 4)
  beta <- ifelse(type == "moderate", sample(c(-1.5, 1.5), NP, TRUE), 0)
  on <- type == "onoff"
  beta[on] <- 10 + alpha[on]; alpha[on] <- -10      # off in A, on in B
  ## simulation
  d <- simulate_dataset(NP, g$m, rep(g$npep, NP), alpha, beta, g$sdPep, g$sdSample)
  X <- model.matrix(~ factor(rep(c("A","B"), each = g$m)))
  ## cache: same count, only one fit
  key <- apply(d$y, 1, function(y)
    paste(c(sort(y[1:g$m]), sort(y[-(1:g$m)])), collapse = ","))
  u <- !duplicated(key); idx <- match(key, key[u])
  Yu <- d$y[u, , drop = FALSE]
  fit_all <- function(f, X) lapply(seq_len(nrow(Yu)), function(i)
    f(Yu[i, ], g$npep, X))[idx]
  p <- list()
  for (mth in names(fitters)) {
    full <- fit_all(fitters[[mth]], X)
    ## wald test
    p[[paste0(mth, "_wald")]] <- test_contrast(full, c(0, 1))$p
    if (grepl("^pc|^bayes", mth)) {
      ## if pseudocount or bayes: LR-test
      ## fit without group
      red <- fit_all(fitters[[mth]], X[, 1, drop = FALSE])
      dev <- function(f) if (is.null(f$deviance)) f$dispersion * f$df else f$deviance
      r <- test_contrast(full, c(0, 1))
      raw <- sqrt(sapply(full, function(f) f$vcov[2, 2]))
      vpost <- (r$se / raw)^2
      stat <- pmax(sapply(red, dev) - sapply(full, dev), 0) / vpost
      p[[paste0(mth, "_lrt")]] <- pf(stat, 1, r$df, lower.tail = FALSE)
    }
  }
  p$logistf_plr <- sapply(seq_len(nrow(Yu)), function(i)
    tryCatch(test_logistf(Yu[i, ], g$npep, X)$p, error = function(e) NA_real_))[idx]
  res <- do.call(rbind, lapply(names(p), function(mth) {
    pp <- p[[mth]]; q <- p.adjust(pp, "BH")
    rej <- function(i, a) mean(!is.na(pp[i]) & pp[i] < a)
    hits <- which(q < 0.05)
    data.frame(g, method = mth,
                ## count null-proteins with alpha
                t1_05 = rej(type == "null", .05), t1_01 = rej(type == "null", .01),
                ## observed real effects
                pow_mod = rej(type == "moderate", .05), pow_onoff = rej(type == "onoff", .05),
                ## FDR after BH
                fdr = if (length(hits)) mean(type[hits] == "null") else 0,
                ## observed On/Off proteins
                tpr_onoff_bh = mean(seq_len(NP)[on] %in% hits),
                ## no p-value
                failed = mean(is.na(pp)))
                ## p value if failed is false
                p_value = if(!failed) pp else NULL
  }))
  saveRDS(res, sprintf("../results/RQ1/cell%02d.rds", k))
}

###############
## SAVE RESULTS
###############

for (k in seq_len(nrow(grid))) {
  if (file.exists(sprintf("../results/RQ1/cell%02d.rds", k))) next
  suppressWarnings(run_cell(k))
}
done <- list.files("../results/RQ1/", "^cell", full.names = TRUE)
cat("cells done:", length(done), "of", nrow(grid), "\n")
if (length(done) == nrow(grid)) {
  all <- do.call(rbind, lapply(done, readRDS))
  write.csv(all, "../results/rq1_grid.csv", row.names = FALSE)
  ## summarise results
  s <- aggregate(cbind(t1_05, t1_01, pow_mod, pow_onoff, fdr, tpr_onoff_bh, failed, p_value) ~ method, all, mean)
  ## by proteins
  s_samples <- aggregate(
    cbind(t1_05, t1_01, pow_mod, pow_onoff, fdr, tpr_onoff_bh, failed, p_value) ~ method + m,
    all, mean)
  ## by peptides
  s_peptides <- aggregate(
    cbind(t1_05, t1_01, pow_mod, pow_onoff, fdr, tpr_onoff_bh, failed, p_value) ~ method + npep,
    all, mean)
  ## by all combinations
  s_all <- aggregate(
    cbind(t1_05, t1_01, pow_mod, pow_onoff, fdr, tpr_onoff_bh, failed, p_value) ~
      method + m + npep + sdPep + sdSample,
    all, mean)
  write.csv(s, "../results/rq1_summary.csv", row.names = FALSE)
  write.csv(s_samples, "../results/rq1_by_samples.csv", row.names = FALSE)
  write.csv(s_peptides, "../results/rq1_by_peptides.csv", row.names = FALSE)
  write.csv(s_all, "../results/rq1_by_combination.csv", row.names = FALSE)
  print(format(s, digits = 2))
  cat("\nmax type I (0.05) over cells\n"); print(aggregate(t1_05 ~ method, all, max))
  cat("\nby samples per group\n"); print(aggregate(cbind(t1_05, pow_onoff) ~ method + m, all, mean), digits = 2)
  cat("\nby npep\n"); print(aggregate(cbind(t1_05, pow_onoff) ~ method + npep, all, mean), digits = 2)
}
