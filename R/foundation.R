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


## load data
data(pe)
## summarise peptides with same protein
pe <- aggregateFeatures(pe, i="peptide", fcol="Proteins", name="protein")
## aggcounts: detected peptides per protein and sample
y <- as.matrix(aggcounts(pe[["protein"]]))
## 
n <- rowData(pe[["protein"]])$.n
names(n) <- rownames(y)


X <- model.matrix(~ condition, data=as.data.frame(colData(pe)))
## binominal GLM for each protein
fits <- lapply(seq_len(nrow(y)), function(i) fit_baseline(y[i,], n[i], X))

head(fits)

L <- c(0, 1, rep(0, ncol(X) - 2))
## moderate dispersions over all proteins + wald
#  calculate logs-odd-ratio. 0 > detected more often
res <- test_contrast(fits, L)
head(res)
# -> new methods change just the fitter, so that moderation and test remain the same
# -> fair comparison

res$padj <- p.adjust(res$p, method="BH")

# get 10 lowest p vals
head(res[order(res$p), ], 10)
sum(res$padj < 0.05, na.rm=T)
hist(res$p, breaks = 20)

plot(res$est, -log10(res$p), xlab = "log OR", ylab = "-log10 p")

#####################
## msqrob2 comparison

pe <- msqrobHurdle(pe, i="protein", formula=~condition)

coefname <- colnames(X)[2] # condition b vs reference
L2 <- makeContrast(paste0(coefname, " = 0"), parameterNames = coefname)
pe <- hypothesisTestHurdle(pe, i="protein", contrast = L2)

ref <- rowData(pe[["protein"]])[[paste0("hurdle_", coefname)]]
head(ref)
colnames(ref)

rownames(res) <- rownames(y)
ref <- ref[rownames(res),] # same order

# comparison df
cmp <- data.frame(est_own = res$est, est_msqrob = ref$logOR,
                  p_own = res$p, p_msqrob = ref$logORpval,
                  row.names = rownames(res))
head(cmp)

all.equal(cmp$est_own, cmp$est_msqrob)
all.equal(cmp$p_own, cmp$p_msqrob)

par(mfrow = c(1,2))
plot(cmp$est_msqrob, cmp$est_own, main = "log OR"); abline(0,1)
plot(-log10(cmp$p_msqrob), -log10(cmp$p_own), main = "-log10 p"); abline(0,1)

## Figure X: Validation of the baseline count model on the pe data.
#Estimated log-odds ratios (left) and -log10 p-values (right) from our implementation (fit_baseline() with test_contrasts(), y-axis) are plotted against those from the count component of msqrob2 (x-axis).
# The contrast used for this plot was that of condition B vs reference (condition A).  
#Each point represents one protein and the solid like marks equality (y=x). The points lie on the diagonal, showing that our implementation reproduces the msqrob2 results.

#################


disp <- sapply(fits, `[[`, "dispersion")
mean(disp < 1, na.rm = TRUE)   # README: ca. 92 %

######################
## priorCount table

y1 <- c(0,0,0,10,10,10)
X1 <- model.matrix(~factor(rep(c("A", "B"), each=3)))

t(sapply(c(0.01, 0.1, 0.5), function(pc) {
  f <- fit_baseline(y1, 10, X1, priorCount = pc)
  se <- sqrt(f$vcov[2,2])
  c(priorCount = pc, logOR = unname(f$coef[2]), SE = se,
    z = unname(f$coef[2]) / se)
}))

ok <- is.finite(disp)
df <- sapply(fits, `[[`, "df")
sq <- limma::squeezeVar(disp[ok], df[ok], legacy = FALSE)
mean(sq$var.post <= 1)   # README: ca. 93 %

#############
## simulation

check <- function(sdPep, sdSample, N = 1000) {
  d <- simulate_dataset(N, 5, rep(10, N), rnorm(N, 0, 1.5), rep(0, N),
                        sdPep, sdSample)
  X <- model.matrix(~ d$x)
  disp <- sapply(seq_len(N), function(i)
    fit_baseline(d$y[i, ], d$n[i], X)$dispersion)
  c(median = median(disp), below1 = mean(disp < 1))
}

set.seed(1)
rbind(reference     = check(0, 0),
      heterogeneity = check(3, 0),
      sample_effect = check(0, 0.5))

## dispersion sinks at heterogenity and increases with sample-effects

#################
## brainstorm RQ3

# which settings in this course resemble this problem?

## single-cell RNA-seq: detecting peptide ~ detecting gene?
# -> MAST detection per sample as covariate

## bulk RNA-seq: peptide-counts per protein ~ read-counts per gene
# -> edgeR / limma with offset

## differential transcript usage: part of a total
# -> quasi-binominal models, eg. satuRn

## note what is count, nominator, noise, etc

##################
## RQ1: SEPERATION
##################

## Cauchy prior and Firth penalty?

