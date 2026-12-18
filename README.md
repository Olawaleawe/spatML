# spatML <img src="https://img.shields.io/badge/R-package-276DC3" align="right"/>

**Spatial Statistics and Machine Learning in R**

*From Spatial Statistics to Explainable and Responsible Geospatial AI*

<!-- badges: start -->
[![R-CMD-check](https://github.com/Olawaleawe/spatML/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Olawaleawe/spatML/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`spatML` is an integrated R framework that takes a spatial analysis from
data checking and exploratory statistics, through spatial statistical
models, to machine learning that is spatially validated, explained in
geographic terms, and audited for fairness, uncertainty and applicability.
Everything uses one consistent `spat_*` interface and returns `sf` objects
and `ggplot2` figures.

## Installation

```r
# From the source tarball
install.packages("spatML_0.1.0.tar.gz", repos = NULL, type = "source")

# Development version
# remotes::install_github("Olawaleawe/spatML")
```

The only hard dependencies are `sf` and `ggplot2`. Modelling engines are
optional: install the ones you need (`ranger`, `xgboost`, `gbm`, `glmnet`,
`e1071`, `nnet`, `mgcv`, `randomForest`, `rpart`).

## Eight components

| Component | Key functions |
|---|---|
| 1. Spatial data management and exploration | `spat_data()`, `spat_check()`, `spat_crs()`, `spat_missing()`, `spat_explore()`, `spat_map()`, `spat_simulate()` |
| 2. Areal and lattice data analysis | `spat_neighbors()`, `spat_weights()`, `spat_moran()`, `spat_local()`, `spat_getis()`, `spat_disease()`, `spat_smooth()`, `spat_sar()`, `spat_gwr()` |
| 3. Geostatistical modelling | `spat_variogram()`, `spat_varfit()`, `spat_krige()`, `spat_krige_cv()`, `spat_grid()` |
| 4. Spatial point pattern analysis | `spat_ppp()`, `spat_kde()`, `spat_ripley()`, `spat_nearest()`, `spat_ppm()` |
| 5. Spatial machine learning | `spat_learners()`, `spat_features()`, `spat_ml()`, `predict()`, `spat_ffs()` |
| 6. Explainable spatial AI | `spat_importance()`, `spat_explain()`, `spat_lime()`, `spat_local_importance()`, `spat_xai_map()` |
| 7. Spatial validation and model diagnostics | `spat_folds()`, `spat_evaluate()`, `spat_compare()`, `spat_diagnostics()`, `spat_fairness()`, `spat_conformal()`, `spat_aoa()`, `spat_audit()` |
| 8. Publication-ready research and reporting | `spat_report()`, `spat_reproducibility()`, `plot()` methods |

## Twelve learners, one interface

`spat_ml()` fits random forests (`ranger`, `randomForest`), gradient
boosting (`xgboost`, `gbm`), elastic net (`glmnet`), support vector
machines (`svm`), neural networks (`nnet`), generalised additive models
(`gam`), regression and classification trees (`rpart`), nearest neighbours
(`knn`) and linear or generalised linear models, for regression and binary
classification, or any user-defined learner. Every model is evaluated with
spatial block, cluster, environmental or buffered cross-validation.

## Distinctive contributions

- **Spatially local Shapley values**: explanations relative to each
  location's own neighbourhood, answering "why is the prediction here
  different from the surrounding area?"
- **Spatial LIME**: local surrogate models whose perturbations are drawn
  from the geographic neighbourhood.
- **Geographically varying feature importance** and Moran tests of the
  spatial structure of every explanation.
- **Spatially weighted conformal prediction intervals** for any learner,
  with coverage checked overall and by region.
- **Geographic fairness audits** and an **integrated model audit**
  scorecard combining validation design, residual autocorrelation,
  calibration, fairness, interval coverage and area of applicability.

## A quick tour

```r
library(spatML)

# Spatial statistics
nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
spat_moran(nc_sids, var = "rate74", nsim = 499, seed = 1)
plot(spat_local(nc_sids, var = "rate74", seed = 1))
spat_sar(rate74 ~ nwprop74, nc_sids, model = "lag")

# Spatial machine learning with spatial cross-validation
soil <- meuse_soil[!is.na(meuse_soil$om), ]
rf <- spat_ml(log(zinc) ~ elev + dist + om + ffreq + soil, soil,
              algorithm = "ranger", validation = "cluster", seed = 1)

# Explainable spatial AI
ex <- spat_explain(rf, background = "local", seed = 1)
summary(ex)
spat_xai_map(ex, c("dist", "elev"))
plot(spat_local_importance(ex))

# Responsible spatial AI
spat_audit(rf, group = "soil", newdata = meuse_soil)
```

## Vignettes

| Vignette | Topic |
|---|---|
| `vignette("spatML")` | Data, areal analysis, disease mapping, spatial regression |
| `vignette("geostatistics")` | Variograms, kriging, point patterns, point process regression |
| `vignette("spatial-ml")` | Learners, spatial cross-validation, benchmarking, classification, feature selection |
| `vignette("explainable-ai")` | Global and local Shapley values, spatial LIME, local importance |
| `vignette("responsible-ai")` | Fairness, conformal intervals, area of applicability, audit, reporting |
| `vignette("simulation-study")` | Simulation study of cross-validation designs |

## Validation against established software

The test suite checks `spatML` against reference implementations:
Moran's I, local Moran's I (total and conditional randomisation),
Getis-Ord statistics and empirical Bayes rates against **spdep**; spatial
lag and error models, standard errors and impacts against **spatialreg**;
empirical variograms and ordinary and universal kriging against **gstat**;
Poisson point process regression against **spatstat.model**; Clark-Evans
tests against **spatstat**. Shapley values and LIME coefficients are
checked against the exact values for linear models.

## Demonstration data

| Dataset | Type | Description |
|---|---|---|
| `nc_sids` | Areal (100 polygons) | SIDS deaths and births in North Carolina counties |
| `meuse_soil` | Geostatistical (155 points) | Heavy metals and covariates in the Meuse floodplain |
| `meuse_grid` | Prediction grid (3103 points) | Covariates on a 40 m grid |
| `redwood_saplings` | Point pattern (62 points) | Clustered redwood saplings |

## Citation

```r
citation("spatML")
```

Awe, O. (2026). *spatML: Spatial Statistics and Machine Learning in R*. R
package version 0.1.0. https://github.com/Olawaleawe/spatML

## License

GPL (>= 3)
