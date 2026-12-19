## Resubmission

This is a resubmission of spatML (now version 0.2.1). In response to the
CRAN review I removed the GitHub Actions badge from README.md, whose URL
(https://github.com/Olawaleawe/spatML/actions/workflows/R-CMD-check.yaml)
was reported as 404. No other URLs to GitHub Actions remain.

## Test environments

* Ubuntu 24.04 (noble), R 4.3.3: R CMD check --as-cran
* win-builder, Windows Server 2022, R Under development (2026-12-17 r91109 ucrt)
* GitHub Actions: macOS release, Windows release, Ubuntu devel, release and
  oldrel-1

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission

  Possibly misspelled words in DESCRIPTION: these are author names (Anselin,
  Besag, Getis, Kononenko, Lindgren, Ord, Pebesma, Ribeiro, Riebler,
  Strumbelj), method and software names (BYM, INLA, Matern, Shapley), "et al"
  in citations, and technical terms (Explainability, geospatial,
  variograms). All are spelled correctly.

  Suggests or Enhances not in mainstream repositories: INLA. It is available
  from the repository given in Additional_repositories. INLA is only used
  when a user requests engine = "inla"; it is never required by examples,
  tests or vignettes, which use the package's own native engines.

## Notes for the CRAN team

* All modelling engines (ranger, xgboost, gbm, glmnet, e1071, nnet, mgcv,
  randomForest, rpart) are in Suggests and are only used when installed;
  tests and examples that need them are skipped otherwise.
* spdep, spatialreg, gstat and spatstat.model are used only in tests, as
  reference implementations for numerical agreement.
* Datasets are derived from openly licensed data distributed with sf, sp and
  spatstat.data; sources are documented and the preparation script is in
  data-raw/ (excluded from the build).
* Examples, tests and vignettes write only to tempdir().
