# Changelog

## spatML 0.1.0

First release of spatML, *from spatial statistics to explainable and
responsible geospatial AI*, organised in eight components.

### 1. Spatial data management and exploration

- [`spat_data()`](https://olawaleawe.github.io/spatML/reference/spat_data.md),
  [`spat_check()`](https://olawaleawe.github.io/spatML/reference/spat_check.md),
  [`spat_crs()`](https://olawaleawe.github.io/spatML/reference/spat_crs.md),
  [`spat_missing()`](https://olawaleawe.github.io/spatML/reference/spat_missing.md)
  (with a Moran test of clustered missingness),
  [`spat_explore()`](https://olawaleawe.github.io/spatML/reference/spat_explore.md),
  [`spat_map()`](https://olawaleawe.github.io/spatML/reference/spat_map.md).
- [`spat_simulate()`](https://olawaleawe.github.io/spatML/reference/spat_simulate.md)
  generates Gaussian random field data for simulation studies and
  teaching.

### 2. Areal and lattice data analysis

- Contiguity, k nearest neighbour and distance-band neighbours, spatial
  weights and lags; global Moran’s I with analytical and permutation
  inference; local Moran’s I with total or conditional randomisation;
  Getis-Ord Gi and Gi\*; disease mapping with SMRs, exact Poisson
  intervals and global or local empirical Bayes smoothing.
- [`spat_sar()`](https://olawaleawe.github.io/spatML/reference/spat_sar.md):
  maximum likelihood spatial lag and spatial error models with
  asymptotic standard errors and direct, indirect and total impacts.
- [`spat_gwr()`](https://olawaleawe.github.io/spatML/reference/spat_gwr.md):
  geographically weighted regression with automatic bandwidth selection
  (cross-validation or AICc).

### 3. Geostatistical modelling

- Empirical and residual variograms, weighted least squares model
  fitting with automatic selection, ordinary and universal kriging,
  leave-one-out kriging cross-validation, prediction grids.

### 4. Spatial point pattern analysis

- Edge-corrected kernel intensity, Ripley’s K and L with CSR envelopes,
  Clark-Evans test, and
  [`spat_ppm()`](https://olawaleawe.github.io/spatML/reference/spat_ppm.md)
  Poisson point process regression (Berman-Turner quadrature).

### 5. Spatial machine learning

- [`spat_ml()`](https://olawaleawe.github.io/spatML/reference/spat_ml.md)
  with twelve learners (ranger, randomForest, xgboost, gbm, glmnet, svm,
  nnet, gam, rpart, knn, lm, glm) or custom learners, for regression and
  binary classification;
  [`spat_learners()`](https://olawaleawe.github.io/spatML/reference/spat_learners.md)
  lists them.
- Spatial block, cluster, environmental and buffered cross-validation.
- [`spat_features()`](https://olawaleawe.github.io/spatML/reference/spat_features.md)
  for spatial feature engineering and
  [`spat_ffs()`](https://olawaleawe.github.io/spatML/reference/spat_ffs.md)
  for forward feature selection with spatial cross-validation.

### 6. Explainable spatial AI

- Permutation importance; Monte Carlo Shapley values with global or
  spatially local reference distributions; spatial LIME; geographically
  varying feature importance; maps and Moran tests of explanations.

### 7. Spatial validation and model diagnostics

- Regression and classification metrics, model comparison, residual
  diagnostics, geographic fairness audits, spatially weighted conformal
  prediction intervals, area of applicability and the integrated
  [`spat_audit()`](https://olawaleawe.github.io/spatML/reference/spat_audit.md)
  scorecard.

### 8. Publication-ready research and reporting

- [`spat_report()`](https://olawaleawe.github.io/spatML/reference/spat_report.md)
  (HTML, Word or PDF) and
  [`spat_reproducibility()`](https://olawaleawe.github.io/spatML/reference/spat_reproducibility.md).

### Validation

- Results are tested against spdep, spatialreg, gstat and
  spatstat.model.
