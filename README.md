**ai generated 15-dec-27**
# Differential detection in proteomics

UGent Statistical Genomics · 2026–27

How do we compare peptide detection between groups when some proteins are always or never detected in one group? We will compare ways to handle separation, estimate dispersion and adapt a count method from another setting.

**Status** · Starter report. The example checks the input format only. No analysis results yet.

[Group 2 roadmap](ROADMAP.md) · [Project assignment](#project-assignment) · [Research questions](#2-research-questions) · [Deliverables](#6-deliverables-and-assessment) · [GitHub checks](#github-checks)

## Start here

Install R and the [Quarto CLI](https://quarto.org/docs/get-started/). From the repository root, run

```sh
Rscript tests/check-counts.R
Rscript scripts/setup.R
quarto install tinytex
quarto render report.qmd
```

The check uses base R. Skip TinyTeX if you already have a working LaTeX installation. For a quick preview, run `quarto render report.qmd --to html`. Submit the completed Quarto source and rendered PDF together. Keep the final Conclusion within two pages.

## Working together

- Put reusable functions in `R/` and scripts for longer runs in `scripts/`. Source functions from the repository root. Add a small reproducible check under `tests/` for each new method.
- Use one row per protein in `y`, one column per sample, peptide totals in `n` and group labels in `x`. Call `check_counts(y, n, x)` before fitting. Keep the same protein IDs, contrast direction and simulation draws across methods.
- Record seeds, scenario settings and package versions. Save expensive runs under `results/` and document the command to regenerate them before referencing them in the report.
- Keep raw inputs in `data/`. See [msqrob2data](https://github.com/statOmics/msqrob2data) for the spike-in and mock datasets. Record the source revision and preprocessing steps when adding imports.
- Use short branches and pull requests. This repository is public. Keep course handouts, private notes, credentials and personal information out of commits.

## GitHub checks

[Check and render report](.github/workflows/report.yml) runs on every push, including README edits, and when a pull request opens, reopens or receives new commits. You can also start it from [Actions → Check and render report → Run workflow](https://github.com/satosamo/statgen-2026/actions/workflows/report.yml).

GitHub shows one check called **report**. It runs these steps in order on a fresh Ubuntu runner. If a step fails, open the run and expand the first failed step in **report** to see the error.

| Step | What GitHub does |
| --- | --- |
| Prepare the runner | Checks out the repository and sets up R. |
| Test counts | Runs `Rscript tests/check-counts.R` using base R. The examples below must all behave as expected. |
| Prepare the PDF tools | Sets up Quarto and TinyTeX and installs the R packages `knitr` and `rmarkdown` with their dependencies. |
| Build the report | Runs `quarto render report.qmd`. This executes the hidden `input-check` chunk on a one-protein example and compiles the PDF. |
| Upload the PDF | Saves `report.pdf` as the **report** artifact. A missing file or failed upload fails the job. Download the artifact from the run summary under **Artifacts**. |

### Why we included the seven count tests

We chose these checks to catch input errors before fitting the [count model](#1-context) through the [common interface](#32-a-common-interface). **The assignment does not require these tests.** The two-group check follows the [simulation design](#34-simulation-design). A binomial model can also accommodate more than two groups.

[The test script](tests/check-counts.R) first verifies that [`check_counts()`](R/check-counts.R) accepts a valid two-protein, four-sample example, including zero and complete detection for a single-peptide protein. It then changes one input at a time and expects each case below to raise an error.

| What the test changes | Why we reject it |
| --- | --- |
| Reverse the named peptide totals | Each protein row must use its own peptide total. Mixing them up changes the denominator and can distort detection rates. |
| Set a peptide total below an observed count | A sample cannot contain more detected peptides than the protein’s total. We need $y_{ij} \leq n_i$. |
| Supply fewer group labels than sample columns | Every sample needs a group label so its counts map to the correct row of the design matrix. |
| Assign every sample to the same group | With only one group, we cannot estimate the difference between groups A and B. |
| Introduce fractional counts | Raw counts represent whole peptides. The fitter adds any fractional pseudo-count later. |
| Introduce negative counts | Zero is the smallest possible number of detected peptides, so $y_{ij} \geq 0$. |
| Replace a peptide total with `NA` | Without $n_i$, the fitter cannot calculate the number of undetected peptides, $n_i - y_{ij}$. |

### What a passing run means

The examples passed and the draft PDF built and uploaded. The workflow does not run `scripts/setup.R`, discover other test files, validate real datasets, assess statistical results or enforce the two-page Conclusion limit. Add new test commands and analysis dependencies to the workflow as the project grows. The check is currently optional for merging into `main`.

### Repository security

GitHub also scans for supported secret patterns and can block pushes containing matching credentials. These protections run separately from **report**. Keep credentials out of commits even if a push passes. Dependabot alerts and automated security updates are currently disabled.

---

## Project assignment

### Separation and dispersion in count-based differential detection for proteomics

**Statistical Genomics — group project (4 sessions of 2.5 h, groups of 3–4 students)**

Lieven Clement · 2026-12-02

> Markdown transcription of `project-sga-2026.pdf`. The links in the session plan point to the matching sections in this edition. The PDF refers to §§7.1, 7.2, 7.3 and 8.2 there, corresponding to §§3.5.1, 3.5.2, 3.5.3 and 4.2 below.

[1 Context](#1-context) · [2 Research questions](#2-research-questions) · [3 Practical set-up](#3-practical-set-up) · [4 Evaluation](#4-evaluation) · [5 Pitfalls](#5-pitfalls) · [6 Deliverables and assessment](#6-deliverables-and-assessment) · [7 Session plan](#7-session-plan) · [8 Reading list](#8-reading-list)

### 1 Context

In label-free shotgun proteomics many proteins have missing intensities: a peptide is not identified in every sample. Missingness is informative — a protein present in one condition and (nearly) absent in the other is often biologically the most interesting one. The `msqrob2` hurdle model (`msqrobHurdle()`) therefore combines two components for every protein:

1. an **intensity component**: a (robust) linear model on the log-intensities that were observed, and
2. a **count component**: a model for the *number of peptides detected* in each sample, $y_j$, out of the number of peptides $n$ identified for the protein in the experiment.

This project is about the count component, implemented in `msqrobGlm()`. For every protein it

- fits a **binomial GLM** with logit link to `cbind(y, n - y) + priorCount`, with a pseudo-count `priorCount = 0.1` added to both successes and failures;
- estimates a **quasi-likelihood dispersion** as residual deviance / residual df;
- moderates the dispersions of all proteins with **empirical Bayes** (`limma::squeezeVar`), and bounds the moderated dispersion from below at 1 (`binomialBound = TRUE`; a bounded fit gets infinite degrees of freedom);
- tests contrasts $L^T\beta$ with a **Wald t-test**: standard error $\sqrt{\tilde{\phi}\,L^T(X^T W X)^{-1}L}$ and the posterior degrees of freedom.

Two features of peptide count data make this model delicate.

**Separation.** A protein with zero detected peptides in all samples of one condition (quasi-complete separation), or zero in one condition and all peptides in the other (complete separation), has an infinite maximum likelihood estimate. The pseudo-count keeps the estimate finite, but the test then depends mostly on the arbitrary value of the pseudo-count. A small illustration (3 vs 3 samples, $n = 10$ peptides, 0 of 10 detected in condition A and 10 of 10 in condition B):

| priorCount | log odds ratio | SE | Wald z |
| ---: | ---: | ---: | ---: |
| 0.01 | 13.8 | 8.17 | 1.69 |
| 0.1 | 9.2 | 2.59 | 3.56 |
| 0.5 | 6.1 | 1.18 | 5.15 |

The same separation pattern also gives very different evidence depending on $n$ ($z = 1.78$ for $n = 1$, $4.41$ for $n = 30$). Two well-established alternatives exist. The MAST method for single-cell RNA-seq (Finak et al. 2015) uses Bayesian logistic regression with weakly informative Cauchy priors on the coefficients (`arm::bayesglm`, Gelman et al. 2008). Firth’s penalised likelihood (Firth 1993), equivalent to a Jeffreys prior, also gives finite estimates under separation (Heinze and Schemper 2002; Kosmidis and Firth 2021).

**Dispersion.** On the `msqrob2` example data `pe` (100 proteins, 5 conditions × 4 samples) 92% of the proteins have a raw dispersion below 1 and 93% end up at the bound of 1. Underdispersion is expected when the peptides of a protein differ in detectability: a sum of Bernoulli variables with different probabilities $p_k$ has variance $\sum_k p_k(1-p_k) \le n\bar{p}(1-\bar{p})$, and peptides that are always (or never) detected add trials without adding variance. Indeed, the dispersion decreases with the fraction of peptides that are detected in all samples (correlation with the log dispersion: −0.52). Conversely, sample-level differences in detection (loading, instrument performance) create overdispersion. With most proteins at the bound, the count tests are probably conservative, but simply removing the bound may make them liberal for separated proteins, whose deviance is close to zero.

### 2 Research questions

**RQ1 — Separation.** How should the count component deal with complete and quasi-complete separation? Compare the pseudo-count approach with Bayesian logistic regression with Cauchy priors (`bayesglm`) and Firth’s penalised logistic regression, and Wald with likelihood ratio tests. Which approach gives a calibrated type I error and good power for on/off proteins, and is it invariant to how the design is parameterised?

**RQ2 — Dispersion.** What drives over- and underdispersion of peptide counts, and which variance model gives calibrated tests? Compare the current deviance-based, bounded quasi-binomial dispersion with alternatives, up to a peptide-level model that accounts for peptide detectability directly.

**RQ3 — Transfer from the course.** Which approaches from this course can be transferred to peptide counts? Earlier in the course, count data were modelled in several settings. Identify settings that share the structure of this problem, motivate the analogy, implement at least one transferred approach and compare it with the `msqrob2` baseline and with your answers to RQ1 and RQ2.

The project ends with an evidence-based **recommendation** for the count component of `msqrob2`.

### 3 Practical set-up

#### 3.1 Groups and roles

Groups of 3–4 students. Divide the work, but every student must be able to understand the whole project.

#### 3.2 A common interface

You do **not** modify `msqrob2`. Instead, every method is a standalone fitter with the same interface, so that all methods go through exactly the same moderation and testing code. A fitter takes the counts of one protein, the number of peptides and the design matrix, and returns the estimates, their unscaled variance-covariance matrix, a dispersion and residual df:

```r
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
```

`fit_baseline()` reproduces `msqrobGlm()` and is the reference method. A common **evaluation harness** applies a fitter to all proteins, moderates the dispersions and tests a contrast `L`:

```r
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
```

Extend the harness where a method needs it (e.g. likelihood ratio tests, other dispersion estimators), but keep it shared between methods.

Some methods fit all proteins jointly instead of one protein at a time. Implement them as **pipeline methods** that take the whole count matrix and return the same columns as `test_contrast()` (estimate, p-value; standard error and df where available), so that all methods are evaluated by the same code.

#### 3.3 Software

R with `msqrob2`, `QFeatures`, `limma`, `arm`, `brglm2`, `logistf`, `lme4`, the other packages used in the course, and Quarto for the report. Install the packages before the first session. Keep all code in a version-controlled project (e.g. a GitHub repository per group).

#### 3.4 Simulation design

Simulate at the **peptide level** and aggregate afterwards: a simulation directly from a binomial model reproduces neither the underdispersion nor its cause. For protein $i$, peptide $k = 1,\ldots,n_i$ and sample $j$ in group $g(j)$:

$$
\operatorname{logit} P(D_{ikj}=1) = \alpha_i + b_{ik} + \beta_i\,x_j + u_j,\qquad
b_{ik} \sim N(0,\sigma_b^2),\quad u_j \sim N(0,\sigma_u^2),
$$

with $D_{ikj}$ the detection indicator, $x_j$ the group indicator, $b_{ik}$ the detectability of peptide $k$, and $u_j$ a sample effect that is **shared by all proteins** of a dataset (loading, run quality). The count is $y_{ij} = \sum_k D_{ikj}$. Draw $\alpha_i$ such that the detection rates range from sparse to almost complete.

```r
simulate_dataset <- function(nProt, nPerGroup, npep, alpha, beta,
                             sdPep, sdSample) {
  x <- rep(0:1, each = nPerGroup)
  u <- rnorm(length(x), 0, sdSample)        # shared by all proteins
  y <- t(sapply(seq_len(nProt), function(i) {
    b   <- rnorm(npep[i], 0, sdPep)
    eta <- outer(alpha[i] + b, beta[i] * x + u, "+")
    colSums(matrix(rbinom(length(eta), 1, plogis(eta)), nrow = npep[i]))
  }))
  list(y = y, n = npep, x = x, truth = beta != 0)
}
```

Suggested factors (do not run the full factorial blindly; motivate your choices):

| Factor | Levels |
| --- | --- |
| samples per group | 3, 5, 10 |
| peptides per protein $n$ | 1, 2, 5, 10, 30 (or drawn from the `pe`/CPTAC distribution) |
| peptide heterogeneity $\sigma_b$ | 0, 1, 3 |
| sample effect $\sigma_u$ | 0, 0.5 |
| effect $\beta$ | 0 (null), moderate (e.g. 1–2), on/off (large enough to cause separation) |

Use enough null proteins to estimate type I error at $\alpha = 0.05$ and $0.01$ precisely, and mix null and non-null proteins in one dataset to evaluate FDR (the empirical Bayes moderation uses all proteins).

#### 3.5 Methods to compare

##### 3.5.1 Separation (RQ1)

- **Pseudo-count** (baseline): `priorCount` 0.01, 0.1 and 0.5.
- **`bayesglm`** (Cauchy prior, as in MAST): `arm::bayesglm` / `arm::bayesglm.fit`, with the default settings (inputs rescaled, prior scale 2.5, intercept scale 10) and without rescaling.
- **Firth** (Jeffreys prior): `brglm2` (`method = "brglmFit"`, types `"MPL_Jeffreys"` and `"AS_mean"`) and `logistf` (penalised likelihood ratio tests and profile intervals). Bonus: implement Firth’s modified score in the IRLS algorithm of the course and check it against `brglm2`.
- **Tests**: Wald (as `msqrob2`) and likelihood ratio (or penalised likelihood ratio) tests.

For every method decide, and justify, what you use as variance-covariance matrix and residual degrees of freedom; for penalised fits these are not obvious.

##### 3.5.2 Dispersion (RQ2)

- deviance-based versus **Pearson** dispersion;
- with and without the **bound at 1**;
- **excluding separated fits** (deviance close to 0) when estimating the empirical Bayes prior;
- **effective number of trials**: only count peptides whose detection varies across samples;
- a **sample-level detection covariate** (proportion of all peptides detected per sample), the proteomics analogue of the cellular detection rate in MAST;
- stretch goal: a **peptide-level model** for the detection indicators, e.g. `lme4::glmer(D ~ group + (1 | peptide) + (1 | sample), family = binomial)`, or fixed peptide effects with a penalty (`brglm2`, `blme::bglmer`). Note that peptides detected in all (or no) samples cause separation of their own.

##### 3.5.3 Transfer from the course (RQ3)

There is no prescribed method. Questions that can guide you:

- Where else in the course did we model counts, and what was the “denominator” or reference for those counts?
- How did the course account for differences between samples that are not of interest, and what is their analogue for peptide detection?
- How did the course handle features that carry little or no information, and under which condition is removing them valid?
- Which tests did the course use for count models, and how do they behave when an estimate diverges?
- How did the course moderate variances, and does that pipeline allow underdispersion?

Requirements for your RQ3 approach:

- make the analogy explicit: what plays the role of the counts, the denominator, the samples and the nuisance effects;
- state what the parameters mean, and on which scale they are estimated;
- check the model assumptions on the peptide count data, and discuss where the analogy breaks down;
- implement it as a fitter or pipeline method, and compare it with the other methods on the same proteins (if your approach removes proteins, also run the other methods on the same subset to separate the effect of the filter from the effect of the model).

### 4 Evaluation

#### 4.1 Metrics

- **Type I error** at $\alpha = 0.05$ and $0.01$ and the p-value distribution under the null, stratified by number of peptides and sparsity.
- **Power** and **achieved versus nominal FDR** (Benjamini–Hochberg), separately for moderate and on/off effects.
- **Estimation**: bias and spread of the log odds ratio where it is finite. If a method estimates a different quantity or uses another scale, compare on p-values and rankings, or convert the estimates to the same scale.
- **Invariance**: do results change when the reference level is changed or sum coding is used?
- **Diagnostics**: fraction of fits at the bound, fraction of fits with (quasi-)separation, failed fits, fraction of proteins removed by a filter.
- **Computation time**, in particular for peptide-level models.

#### 4.2 Real data

Available from [statOmics/msqrob2data](https://github.com/statOmics/msqrob2data) (see the import code in the Proteomics Data Analysis chapters of the course):

- **`pe`** (in `msqrob2`): subset of 100 proteins of an *E. coli* spike-in in a human background (PXD003881), 5 spike-in levels, 4 replicates each. *E. coli* proteins are differentially abundant, human proteins are not; identify the *E. coli* proteins from their UniProt accessions (the full dataset in `msqrob2data` is preferable for evaluation).
- **CPTAC** (`dda/cptacAvsB_lab3/peptides.txt`): UPS1 proteins spiked in a yeast background at two concentrations, 3 vs 3. UPS1 proteins are true positives, yeast proteins are true negatives.
- **Mock comparisons** (`dda/cancer/peptides9vs9.txt`): split the samples *within one condition* at random into two groups; all findings are false positives. Repeat for several random splits.

Note that in spike-in data “differential abundance” and “differential detection” are related but not identical; discuss what ground truth means for the count component.

### 5 Pitfalls

- A Wald statistic can *decrease* when the effect grows (Hauck–Donner): look at estimates and standard errors, not only at p-values.
- A residual deviance close to zero under separation looks like a precise dispersion estimate but is an artefact; it also influences the empirical Bayes prior of all proteins.
- With the bound at 1 the degrees of freedom become infinite: the t-test turns into a z-test.
- `bayesglm` rescales the inputs by default; the amount of shrinkage of a contrast then depends on the design and its coding.
- Penalised fits change the meaning of the variance-covariance matrix and of the residual degrees of freedom.
- Proteins with a single peptide ($n = 1$) are common; check every method explicitly on them.
- A method borrowed from another setting brings its assumptions along: check them on peptide counts, e.g. near the bounds 0 and $n$.
- Fix random seeds and save simulation results, so that figures can be rebuilt without rerunning everything.

### 6 Deliverables and assessment

1. **Report** (Quarto + rendered PDF document): methods, simulation design, results for RQ1–RQ3, recommendation and limitations. The report must render from the code in the repository. At the end of the report, you should include a **Conclusion section of max 2 pages** reporting your findings.

Assessment criteria: statistical correctness and depth, quality of the simulation design, the motivation of the transfer in RQ3, critical interpretation (including limitations), reproducibility, clarity of report and presentation, and the ability of every group member to explain all parts of the project.

### 7 Session plan

#### 7.1 Session 1 — Foundations and baseline

- Introduction by the lecturer: the hurdle model, the count component, separation and dispersion.
- Load the `pe` data, aggregate peptides to proteins (`aggregateFeatures()`; counts via `aggcounts()`, number of peptides in `rowData(...)$.n`). Reproduce `msqrobGlm()` with `fit_baseline()` + harness. Reproduce the `priorCount` table of Section 1 and the dispersion summary.
- Write the simulator. Check that it reproduces underdispersion when peptide detectability varies, and overdispersion when sample effects are present.
- Brainstorm on RQ3: which settings in the course resemble this problem?

**Output:** baseline fitter and harness that run on real and simulated data; simulator v1; a first list of candidate approaches for RQ3.

#### 7.2 Session 2 — Separation (RQ1)

- Short discussion: what do the Cauchy prior and Firth’s penalty do, and on which scale?
- Implement the separation fitters ([Section 3.5.1](#351-separation-rq1)) behind the common interface. Check them on hand-made separated, quasi-separated and non-separated examples.
- Run a small simulation grid: null proteins and on/off proteins. First results on type I error and power. Check invariance to the parameterisation.
- Between sessions: run the full RQ1 grid; choose and motivate the RQ3 approach(es).

**Output:** RQ1 fitters, first RQ1 results, RQ3 plan.

#### 7.3 Session 3 — Dispersion (RQ2) and transfer (RQ3)

- Diagnose dispersion in simulation and in `pe`: dispersion versus number of peptides, fraction of always-detected peptides, peptide heterogeneity and sample effects.
- Implement and compare the dispersion options ([Section 3.5.2](#352-dispersion-rq2)). Stretch goal: the peptide-level model.
- Implement the RQ3 approach(es) ([Section 3.5.3](#353-transfer-from-the-course-rq3)) and run them on the simulated data.
- Stand-up. Between sessions: run the full RQ2 and RQ3 grids, prepare the real data.

**Output:** RQ2 and RQ3 methods and results.

#### 7.4 Session 4 — Real data and synthesis

- Apply the most promising methods, including your RQ3 approach, to the real data ([Section 4.2](#42-real-data)): spike-in ground truth and mock (null) comparisons.
- Synthesis: which method(s) do you recommend, and why? What are the limitations?

### 8 Reading list

- The course notes, in particular the chapters on generalised linear models, RNA-seq and single-cell RNA-seq.
- Albert, A. and Anderson, J. A. (1984). On the existence of maximum likelihood estimates in logistic regression models. *Biometrika* 71, 1–10.
- Hauck, W. W. and Donner, A. (1977). Wald’s test as applied to hypotheses in logit analysis. *Journal of the American Statistical Association* 72, 851–853.
- Firth, D. (1993). Bias reduction of maximum likelihood estimates. *Biometrika* 80, 27–38.
- Heinze, G. and Schemper, M. (2002). A solution to the problem of separation in logistic regression. *Statistics in Medicine* 21, 2409–2419.
- Gelman, A., Jakulin, A., Pittau, M. G. and Su, Y.-S. (2008). A weakly informative default prior distribution for logistic and other regression models. *The Annals of Applied Statistics* 2, 1360–1383.
- Kosmidis, I. and Firth, D. (2021). Jeffreys-prior penalty, finiteness and shrinkage in binomial-response generalized linear models. *Biometrika* 108, 71–82.
- McCullagh, P. and Nelder, J. A. (1989). *Generalized Linear Models*, 2nd ed., Chapman & Hall — chapters on binomial data and quasi-likelihood.
- Smyth, G. K. (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3, Article 3.
- Finak, G. et al. (2015). MAST: a flexible statistical framework for assessing transcriptional changes and characterizing heterogeneity in single-cell RNA sequencing data. *Genome Biology* 16, 278 (see Additional file 1, Section 2.2).
- Goeminne, L. J. E., Sticker, A., Martens, L., Gevaert, K. and Clement, L. (2020). MSqRob takes the missing hurdle: uniting intensity- and count-based proteomics. *Analytical Chemistry* 92, 6278–6287.
