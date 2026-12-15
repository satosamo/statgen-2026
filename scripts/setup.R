options(repos = c(CRAN = "https://cloud.r-project.org"))
packages <- c("knitr", "rmarkdown", "msqrob2", "QFeatures", "limma",
              "arm", "brglm2", "logistf", "lme4")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
missing_packages <- function() {
  packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
}
needed <- missing_packages()
if (length(needed)) BiocManager::install(needed, ask = FALSE, update = FALSE)
if (length(missing_packages())) stop("Missing packages: ", paste(missing_packages(), collapse = ", "))
