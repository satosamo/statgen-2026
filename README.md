# Differential detection in proteomics

UGent Statistical Genomics · 2026–27

How do we compare peptide detection between groups when some proteins are always or never detected in one group? We will compare ways to handle separation, estimate dispersion and adapt a count method from another setting.

**Status** · Starter report. The example checks the input format only. No analysis results yet.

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

GitHub Actions runs the count checks and uploads the rendered PDF as a workflow artifact. The starter build installs only knitr and rmarkdown. Extend the workflow when the report starts using analysis packages.
