# spatML 0.2.1

* Resubmission: removed the GitHub Actions badge from the README, whose
  workflow URL was reported as invalid by CRAN's incoming checks.

# spatML 0.2.0

## Bayesian spatial models

* `spat_bym2()`: Bayesian disease mapping with BYM2, Besag (ICAR) or iid
  random effects for Poisson or binomial counts. The scaled ICAR component
  follows Sorbye and Rue (2014) and Riebler et al. (2016), with sum-to-zero
  constraints per connected component and independent effects for islands.
  Two engines: `"native"` (Laplace approximation with hyperparameters at their
  posterior mode, PC prior on the standard deviation) and `"inla"` (full INLA
  with PC priors, when the INLA package is installed). Output includes
  posterior relative risks with 95% intervals, exceedance probabilities,
  area random effects, log marginal likelihood, DIC and WAIC, and maps of
  risk, exceedance, effects and uncertainty.
* `spat_mesh()`: triangular mesh with outer extension, finite element mass
  and stiffness matrices, and projection to observation locations.
* `spat_spde()`: Matern (smoothness 1) geostatistical models through the
  SPDE approach, with exact sparse maximum likelihood (`"native"`) or INLA
  with PC priors (`"inla"`), fixed effects, predictions and standard errors.
* New vignette `bayesian-spatial`.

## Validation

* BYM2 relative risks agree with an MRF smoother in mgcv (correlation above
  0.99); the model reduces to the Poisson GLM when there is no extra
  variation; the scaled ICAR has unit geometric mean variance.
* SPDE predictions agree with Matern kriging in gstat (correlation above
  0.999); finite element matrices satisfy exact consistency checks.

## Dependencies

* Matrix moves to Imports; INLA is suggested from its own repository
  (`Additional_repositories`).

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
