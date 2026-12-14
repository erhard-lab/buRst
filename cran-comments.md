## Resubmission

This is a resubmission of buRst 0.1.1 following CRAN feedback.

Changes in response to the latest review:

- The acronym RNA is now explained in the Description field
  ("ribonucleic acid (RNA)").
- All `\dontrun{}` examples were replaced by `\donttest{}`. They are now
  self-contained, run on small simulated data, and write only to `tempdir()`.
- `SimulateReads()` (R/90_simulation.R) no longer has default output paths
  (`h5_path`, `burstMC_file` default to `NULL`; output requires an explicit
  `output_prefix`, `targets_dir` or `h5_path`); without one, an informative
  error is raised. The same applies to `simulateBursting(ntr.sim = TRUE)`.
  Examples, vignettes and tests write only to `tempdir()`.

Earlier in this resubmission cycle, the Title field in DESCRIPTION was corrected to title case,
as requested.

The GitHub repository is now publicly accessible, resolving the
previously reported URL issues.

## Initial submission

This is the first CRAN submission of buRst (version 0.1.1).

## R CMD check results

The package has been tested using R-hub on the following platforms:

- Windows, R-devel
- macOS, R-devel
- Linux, R-devel
- Ubuntu Linux, R-release

The final checks completed successfully with no errors, warnings, or notes.

## Additional information

The package includes C++ code using Rcpp.

The package provides likelihood-based methods for inferring transcriptional bursting dynamics from single-cell RNA sequencing data with metabolic RNA labeling.