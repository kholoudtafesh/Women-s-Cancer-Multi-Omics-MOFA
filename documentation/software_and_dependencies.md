# Software and dependencies

## Main analysis environment

The project is implemented primarily in R. The source script includes the use of UCSCXenaTools for TCGA data acquisition and MOFA2 for multi-omics factor analysis. It also uses reticulate as part of its computational workflow.

## Reproducibility requirements

The complete package list and exact versions should be verified from the original script and the environment in which the analysis was run. A verified lockfile or complete session record was not supplied with the project materials reviewed for this repository.

Before reproducing the workflow:
1. Review the package-loading and installation sections of the original R script.
2. Confirm the R version and package versions available in the intended environment.
3. Review any Python dependencies required through reticulate and MOFA2.
4. Update machine-specific paths for the local environment without changing the scientific analysis logic.
5. Record software versions and execution details for the reproduced run.

No unverified package versions are asserted in this document.
