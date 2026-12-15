**ai generated 15-dec-27**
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

### Count test cases

[The test script](tests/check-counts.R) calls [`check_counts()`](R/check-counts.R) on a two-protein, four-sample example. It must accept valid counts, including zero and complete detection for a single-peptide protein. It must raise an error for each of these seven changes, tested separately.

- Reverse the named peptide totals so they no longer match the protein rows.
- Set a protein's peptide total below an observed count.
- Supply fewer group labels than sample columns.
- Assign every sample to the same group.
- Introduce fractional counts.
- Introduce negative counts.
- Replace a peptide total with `NA`.

### What a passing run means

The examples passed and the draft PDF built and uploaded. The workflow does not run `scripts/setup.R`, discover other test files, validate real datasets, assess statistical results or enforce the two-page Conclusion limit. Add new test commands and analysis dependencies to the workflow as the project grows. The check is currently optional for merging into `main`.

### Repository security

GitHub also scans for supported secret patterns and can block pushes containing matching credentials. These protections run separately from **report**. Keep credentials out of commits even if a push passes. Dependabot alerts and automated security updates are currently disabled.
