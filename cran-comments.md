## Submission

This is the first submission of spatML (version 0.1.0).

## Test environments

* Ubuntu 24.04 (noble), R 4.3.3: R CMD check --as-cran
* GitHub Actions (to run after the repository is created): macOS release,
  Windows release, Ubuntu devel, release and oldrel-1
* win-builder R-devel (to run before submission)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission

  Possibly misspelled words in DESCRIPTION are author names and technical
  terms (e.g. Getis, Kononenko, Strumbelj, Pebesma, kriging, geospatial,
  LIME).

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
