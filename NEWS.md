# spatML 0.1.0

First release of spatML, *from spatial statistics to explainable and
responsible geospatial AI*, organised in eight components.

## 1. Spatial data management and exploration

* `spat_data()`, `spat_check()`, `spat_crs()`, `spat_missing()` (with a
  Moran test of clustered missingness), `spat_explore()`, `spat_map()`.
* `spat_simulate()` generates Gaussian random field data for simulation
  studies and teaching.

## 2. Areal and lattice data analysis

* Contiguity, k nearest neighbour and distance-band neighbours, spatial
  weights and lags; global Moran's I with analytical and permutation
  inference; local Moran's I with total or conditional randomisation;
  Getis-Ord Gi and Gi*; disease mapping with SMRs, exact Poisson intervals
  and global or local empirical Bayes smoothing.
* `spat_sar()`: maximum likelihood spatial lag and spatial error models
  with asymptotic standard errors and direct, indirect and total impacts.
* `spat_gwr()`: geographically weighted regression with automatic
  bandwidth selection (cross-validation or AICc).

## 3. Geostatistical modelling

* Empirical and residual variograms, weighted least squares model fitting
  with automatic selection, ordinary and universal kriging, leave-one-out
  kriging cross-validation, prediction grids.

## 4. Spatial point pattern analysis

* Edge-corrected kernel intensity, Ripley's K and L with CSR envelopes,
  Clark-Evans test, and `spat_ppm()` Poisson point process regression
  (Berman-Turner quadrature).

## 5. Spatial machine learning

* `spat_ml()` with twelve learners (ranger, randomForest, xgboost, gbm,
  glmnet, svm, nnet, gam, rpart, knn, lm, glm) or custom learners, for
  regression and binary classification; `spat_learners()` lists them.
* Spatial block, cluster, environmental and buffered cross-validation.
* `spat_features()` for spatial feature engineering and `spat_ffs()` for
  forward feature selection with spatial cross-validation.

## 6. Explainable spatial AI

* Permutation importance; Monte Carlo Shapley values with global or
  spatially local reference distributions; spatial LIME; geographically
  varying feature importance; maps and Moran tests of explanations.

## 7. Spatial validation and model diagnostics

* Regression and classification metrics, model comparison, residual
  diagnostics, geographic fairness audits, spatially weighted conformal
  prediction intervals, area of applicability and the integrated
  `spat_audit()` scorecard.

## 8. Publication-ready research and reporting

* `spat_report()` (HTML, Word or PDF) and `spat_reproducibility()`.

## Validation

* Results are tested against spdep, spatialreg, gstat and spatstat.model.
