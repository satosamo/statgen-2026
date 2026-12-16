# Statistical Genomics · Group 2 roadmap

## Work split · 16–20 December 2026

**Due Sunday 20 December · 25% of the course.** We start on Wednesday 16 December, so aim to have a submission-ready PDF on Saturday. The group needs to recommend how the count component of `msqrob2` should handle separation and dispersion in peptide detection.

**Kati · RQ1 Separation** — Build the baseline and compare tests for on/off proteins. Check the E. coli spike-in. Review Matej.

**Matej · RQ2 Dispersion** — Build the peptide simulator and compare variance estimates. Check the CPTAC spike-in. Review Anhi.

**Anhi · RQ3 Course transfer** — Build the shared evaluation code and test one method from the course. Run mock comparisons. Review Kati.

**First check-in · Wed 16 Dec.** Agree on a single group contrast and a daily check-in time, and check what already works from class. Everyone installs the packages with `Rscript scripts/setup.R` and renders `report.qmd` once. Kati confirms the Ufora roster, exact cutoff and upload requirements the same day. If the cutoff is earlier than Sunday evening, move every milestone forward.

**Equal budget per person · 16 active hours.** Allow 3 h for the shared code, 5 h for your method and simulations, 2 h for real data, 3 h for your figure and report section, 2 h for review and rehearsal, and 1 h for coordination and hand-in. That is about 2 h on Wednesday, 5 h on Thursday, 5 h on Friday and 4 h on Saturday. Total team budget is 48 h. Rebalance at the Thursday check-in. If someone is more than an hour over budget, the person with the most time left takes a named task such as a real-data run or figure.

[Research questions](README.md#2-research-questions)
[Assessment](README.md#6-deliverables-and-assessment)

## Daily milestones

**Wed 16 Dec · Start in parallel.** Kati commits a tiny example with its baseline output. Matej commits a seeded dataset with known effects. Anhi adds a scoring function and a sample results table and splits `report.qmd` into one included file per section. Everyone checks that the same example runs locally and posts blockers before the day ends.

**Thu 17 Dec · Connect the code and freeze the comparisons.** By midday, Kati reproduces the brief’s baseline checks, Matej verifies the dispersion patterns and Anhi scores the baseline and renders one plot. Together, run one small dataset through all three approaches and estimate the runtime. At the afternoon check-in, agree on scenarios, repetitions, filters, metrics and which result files to commit, and rebalance hours. Each owner then runs their methods on the same saved datasets, checks failed fits and leaves the full runs going overnight.

**Fri 18 Dec · Test on real data.** In the morning, check the overnight runs and select promising RQ1 and RQ2 variants together. Each person runs the baseline, both variants and the RQ3 transfer on their own dataset: Kati on the E. coli spike-in, Matej on CPTAC and Anhi on the mock splits. Commit the results, one main figure with a caption and a draft section by evening.

**Sat 19 Dec · Finish the report.** Exchange reviews in the morning. Resolve discrepancies together, agree on the recommendation and render from a clean checkout. Aim for a final PDF by 18:00. Submit early if the folder is open and everyone approves.

**Sun 20 Dec · Submission buffer.** Check the receipt or finish the upload well before the confirmed cutoff. If access fails, save evidence and contact the teaching team immediately.

**Scope for a late start.** Leave out bonus IRLS and the peptide mixed model unless the core results are done by Friday noon. If time still runs short, drop the 5 vs 5 repeats and extra scenarios next. Keep all three questions, a justified simulation design, spike-in and mock checks, and a reproducible report. Document failed methods and limitations.

[Session plan](README.md#7-session-plan)

## Kati · RQ1 Separation

**Shared code · `R/baseline.R`.** Aggregate `pe` to protein counts and peptide totals. Reproduce `msqrobGlm` with the brief’s standalone `fit_baseline` and `test_contrast`. Check the 3 vs 3 example with 10 peptides against the brief’s prior-count table. Verify the raw and bounded dispersion summaries on `pe` with Matej.

**Question.** Which method controls false positives and retains power when one group has no detections?

Compare pseudo-counts 0.01, 0.1 and 0.5, Cauchy `bayesglm` with and without rescaling, and Firth fits using `brglm2` and `logistf`. Compare Wald and appropriate likelihood-ratio or penalised likelihood-ratio tests. Justify covariance and residual degrees of freedom for each fit.

Test ordinary, quasi-separated and completely separated examples, including single-peptide proteins. Reverse the reference level and try sum coding while preserving the contrast. Inspect estimates and standard errors when the Wald statistic falls as effects increase.

**Real data and report.** Use the E. coli spike-in against the human background. Record the levels compared and how you mapped proteins to species. Plot null error and on/off power by method and coding. Write the baseline and RQ1 sections. Send Anhi your test labels and fit diagnostics.

**Review Matej.** Trace one protein through moderation and explain what changes at the bound.

[Baseline checks](README.md#1-context)
[Separation methods](README.md#351-separation-rq1)

## Matej · RQ2 Dispersion

**Shared code · `R/simulate.R`.** Generate binary detections per peptide, then aggregate to protein counts. Keep each peptide’s detectability fixed across samples and share each sample effect across proteins. Save indicators, totals, design, effects, truth labels, scenario IDs and seeds so Kati and Anhi can reuse identical data.

**Question.** When does the lower bound of 1 protect calibration, and when does it cost power?

Start with no heterogeneity or sample effects. Vary peptide heterogeneity alone, sample effects alone, then both. Check for underdispersion and overdispersion before launching the full runs. In `pe`, relate dispersion to peptide count and the fraction always detected.

Compare deviance and Pearson dispersion with and without the bound. Check how excluding separated fits from prior estimation changes the results. Test counting only varying peptides and adding a sample detection-rate covariate. Flag proteins with no varying peptides and compare on matched subsets.

**Real data and report.** Compare UPS1 with the yeast background in CPTAC, 3 vs 3. Plot calibration and the fraction at the bound across scenarios. Write the simulation design and RQ2 sections. Give Kati and Anhi the scenario definitions and protein IDs.

**Review Anhi.** Verify that the transfer handles zero and full counts and that filtering is fair.

[Simulator](README.md#34-simulation-design)
[Dispersion options](README.md#352-dispersion-rq2)

## Anhi · RQ3 Course transfer

**Shared code · `R/evaluate.R` and `report.qmd`.** Accept all methods’ results in one table. Join simulation truth by dataset and protein ID. Check that the baseline reproduces a hand-counted set of discoveries. Give Kati and Matej an example call and their own included Quarto files to edit.

**Question.** Can borrowing information across proteins stabilise inference when counts are sparse?

**Proposed transfer.** Apply the course’s limma linear modelling and empirical Bayes variance moderation to empirical logits, `log((y + 0.5) / (n - y + 0.5))`. Proteins are features, samples are columns, y counts detections and n is the peptide total. Estimate the group difference in mean transformed values. Explain how sample detection quality can shift many features together.

Check residual spread against n and detection rate, especially at 0, n and n = 1. Explain the effect of the correction and where a continuous model is a poor approximation. Compare p-values and rankings with the baseline and RQ1/RQ2 on identical proteins. Distinguish the transformed mean difference from a fitted logistic coefficient.

**Real data and report.** Repeat seeded random splits within one condition of the cancer dataset. All discoveries in these mock comparisons are false positives. Show the fraction of splits with discoveries and the number per split. Write the transfer rationale, RQ3 results and evaluation definitions.

**Review Kati.** Check that recoding the design preserves the same biological contrast.

[Transfer requirements](README.md#353-transfer-from-the-course-rq3)
[Real datasets](README.md#42-real-data)

## Shared analysis checks

**One interface.** Keep `msqrob2` unchanged. Standalone fitters take `y, n, X` and return `coef, vcov, dispersion, df`. Check every input matrix with `check_counts(y, n, x)` before fitting. Use the same moderation and testing code where applicable. Matrix-wide methods return comparable results. Save scenario, replicate, protein ID, method, test, estimate, scale, SE, df, p-value, flags and runtime. Mark unavailable fields explicitly.

**Saved results.** The repository ignores `results/` and `*.rds`, so a fresh checkout has no saved runs. At the Thursday freeze, agree which compact result tables to commit so the report rebuilds every figure without rerunning simulations. Matej adds each package the report loads to the GitHub workflow, which currently installs only `knitr` and `rmarkdown`.

**Starting grid.** Use 3 samples per group to stress separation and repeat key cases with 5 if time allows. Mix proteins with 1, 5 and 30 peptides and sparse to near-complete detection. Compare peptide SD 0 or 3 and sample SD 0 or 0.5. Include null, moderate and on/off effects together. Pilot the on/off size to verify separation. Choose independent repetitions using runtime and precision at the 1% null threshold. Report uncertainty across datasets because proteins share sample effects.

**Score every method.** By peptide count and sparsity, show null p-values and type I error at 0.05 and 0.01. Apply Benjamini–Hochberg within each dataset and method. Average the false discovery proportion across replicates, counting zero for no discoveries. Compare achieved and nominal FDR, and show power separately for moderate and on/off effects.

**Explain discrepancies.** Check bias and spread for comparable finite log odds ratios, coding sensitivity, separation, bound hits, failed fits, filtering and runtime. Count failures explicitly. Rerun comparators on any restricted protein set. Discuss why spike-in abundance changes need not imply detection changes.

[Common interface](README.md#32-a-common-interface)
[Evaluation criteria](README.md#41-metrics)

## Final review and submission

**Each author** commits runnable code, saved results, a labelled figure, the corresponding methods and findings, one limitation and a proposed recommendation by Friday evening. Include data sources, fixed seeds, package versions and the command to regenerate results. Use relative paths.

**Each reviewer** reproduces one result from the next person’s section on Saturday morning and checks the text against the figure: Kati reviews Matej, Matej reviews Anhi and Anhi reviews Kati. Then each person explains the other two questions aloud. Everyone should be able to defend the whole project.

**Together** decide which method to recommend for the count component. Prioritise calibrated error rates, then compare power, stability and runtime. State where the recommendation breaks down. End the report with a **Conclusion of at most two pages** covering all three questions.

**Kati** checks the final PDF for missing figures, clipped labels, names and the two-page limit. After all three approve, Kati submits once for Group 2 under Ufora → Assignments → Project and shares the receipt.

**Matej** renders from a fresh checkout with `quarto render report.qmd --to pdf`. Confirm that saved results rebuild the figures and no personal file paths are needed. The GitHub check renders the same PDF on every push. Matej is the backup submitter only if Kati hands over explicitly.

**Anhi** assembles the reviewed sections and confirms the Quarto source and rendered PDF match the same repository version. Check any extra file or repository instructions in the submission folder.

[Deliverables and assessment](README.md#6-deliverables-and-assessment)
