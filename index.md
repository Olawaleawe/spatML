# spatML ![](https://img.shields.io/badge/R-package-276DC3)

**Spatial Statistics and Machine Learning in R**

*From Spatial Statistics to Explainable and Responsible Geospatial AI*

`spatML` is an integrated R framework that takes a spatial analysis from
data checking and exploratory statistics, through spatial statistical
models, to machine learning that is spatially validated, explained in
geographic terms, and audited for fairness, uncertainty and
applicability. Everything uses one consistent `spat_*` interface and
returns `sf` objects and `ggplot2` figures.

## Installation

``` r

# From the source tarball
install.packages("spatML_0.1.0.tar.gz", repos = NULL, type = "source")

# Development version
# remotes::install_github("Olawaleawe/spatML")
```

The only hard dependencies are `sf` and `ggplot2`. Modelling engines are
optional: install the ones you need (`ranger`, `xgboost`, `gbm`,
`glmnet`, `e1071`, `nnet`, `mgcv`, `randomForest`, `rpart`).

## Eight components

| Component | Key functions |
|----|----|
| 1\. Spatial data management and exploration | [`spat_data()`](https://olawaleawe.github.io/spatML/reference/spat_data.md), [`spat_check()`](https://olawaleawe.github.io/spatML/reference/spat_check.md), [`spat_crs()`](https://olawaleawe.github.io/spatML/reference/spat_crs.md), [`spat_missing()`](https://olawaleawe.github.io/spatML/reference/spat_missing.md), [`spat_explore()`](https://olawaleawe.github.io/spatML/reference/spat_explore.md), [`spat_map()`](https://olawaleawe.github.io/spatML/reference/spat_map.md), [`spat_simulate()`](https://olawaleawe.github.io/spatML/reference/spat_simulate.md) |
| 2\. Areal and lattice data analysis | [`spat_neighbors()`](https://olawaleawe.github.io/spatML/reference/spat_neighbors.md), [`spat_weights()`](https://olawaleawe.github.io/spatML/reference/spat_weights.md), [`spat_moran()`](https://olawaleawe.github.io/spatML/reference/spat_moran.md), [`spat_local()`](https://olawaleawe.github.io/spatML/reference/spat_local.md), [`spat_getis()`](https://olawaleawe.github.io/spatML/reference/spat_getis.md), [`spat_disease()`](https://olawaleawe.github.io/spatML/reference/spat_disease.md), [`spat_smooth()`](https://olawaleawe.github.io/spatML/reference/spat_smooth.md), [`spat_sar()`](https://olawaleawe.github.io/spatML/reference/spat_sar.md), [`spat_gwr()`](https://olawaleawe.github.io/spatML/reference/spat_gwr.md) |
| 3\. Geostatistical modelling | [`spat_variogram()`](https://olawaleawe.github.io/spatML/reference/spat_variogram.md), [`spat_varfit()`](https://olawaleawe.github.io/spatML/reference/spat_varfit.md), [`spat_krige()`](https://olawaleawe.github.io/spatML/reference/spat_krige.md), [`spat_krige_cv()`](https://olawaleawe.github.io/spatML/reference/spat_krige_cv.md), [`spat_grid()`](https://olawaleawe.github.io/spatML/reference/spat_grid.md) |
| 4\. Spatial point pattern analysis | [`spat_ppp()`](https://olawaleawe.github.io/spatML/reference/spat_ppp.md), [`spat_kde()`](https://olawaleawe.github.io/spatML/reference/spat_kde.md), [`spat_ripley()`](https://olawaleawe.github.io/spatML/reference/spat_ripley.md), [`spat_nearest()`](https://olawaleawe.github.io/spatML/reference/spat_nearest.md), [`spat_ppm()`](https://olawaleawe.github.io/spatML/reference/spat_ppm.md) |
| 5\. Spatial machine learning | [`spat_learners()`](https://olawaleawe.github.io/spatML/reference/spat_learners.md), [`spat_features()`](https://olawaleawe.github.io/spatML/reference/spat_features.md), [`spat_ml()`](https://olawaleawe.github.io/spatML/reference/spat_ml.md), [`predict()`](https://rdrr.io/r/stats/predict.html), [`spat_ffs()`](https://olawaleawe.github.io/spatML/reference/spat_ffs.md) |
| 6\. Explainable spatial AI | [`spat_importance()`](https://olawaleawe.github.io/spatML/reference/spat_importance.md), [`spat_explain()`](https://olawaleawe.github.io/spatML/reference/spat_explain.md), [`spat_lime()`](https://olawaleawe.github.io/spatML/reference/spat_lime.md), [`spat_local_importance()`](https://olawaleawe.github.io/spatML/reference/spat_local_importance.md), [`spat_xai_map()`](https://olawaleawe.github.io/spatML/reference/spat_xai_map.md) |
| 7\. Spatial validation and model diagnostics | [`spat_folds()`](https://olawaleawe.github.io/spatML/reference/spat_folds.md), [`spat_evaluate()`](https://olawaleawe.github.io/spatML/reference/spat_evaluate.md), [`spat_compare()`](https://olawaleawe.github.io/spatML/reference/spat_compare.md), [`spat_diagnostics()`](https://olawaleawe.github.io/spatML/reference/spat_diagnostics.md), [`spat_fairness()`](https://olawaleawe.github.io/spatML/reference/spat_fairness.md), [`spat_conformal()`](https://olawaleawe.github.io/spatML/reference/spat_conformal.md), [`spat_aoa()`](https://olawaleawe.github.io/spatML/reference/spat_aoa.md), [`spat_audit()`](https://olawaleawe.github.io/spatML/reference/spat_audit.md) |
| 8\. Publication-ready research and reporting | [`spat_report()`](https://olawaleawe.github.io/spatML/reference/spat_report.md), [`spat_reproducibility()`](https://olawaleawe.github.io/spatML/reference/spat_reproducibility.md), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |

## Twelve learners, one interface

[`spat_ml()`](https://olawaleawe.github.io/spatML/reference/spat_ml.md)
fits random forests (`ranger`, `randomForest`), gradient boosting
(`xgboost`, `gbm`), elastic net (`glmnet`), support vector machines
(`svm`), neural networks (`nnet`), generalised additive models (`gam`),
regression and classification trees (`rpart`), nearest neighbours
(`knn`) and linear or generalised linear models, for regression and
binary classification, or any user-defined learner. Every model is
evaluated with spatial block, cluster, environmental or buffered
cross-validation.

## Distinctive contributions

- **Spatially local Shapley values**: explanations relative to each
  location’s own neighbourhood, answering “why is the prediction here
  different from the surrounding area?”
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

``` r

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
|----|----|
| [`vignette("spatML")`](https://olawaleawe.github.io/spatML/articles/spatML.md) | Data, areal analysis, disease mapping, spatial regression |
| [`vignette("geostatistics")`](https://olawaleawe.github.io/spatML/articles/geostatistics.md) | Variograms, kriging, point patterns, point process regression |
| [`vignette("spatial-ml")`](https://olawaleawe.github.io/spatML/articles/spatial-ml.md) | Learners, spatial cross-validation, benchmarking, classification, feature selection |
| [`vignette("explainable-ai")`](https://olawaleawe.github.io/spatML/articles/explainable-ai.md) | Global and local Shapley values, spatial LIME, local importance |
| [`vignette("responsible-ai")`](https://olawaleawe.github.io/spatML/articles/responsible-ai.md) | Fairness, conformal intervals, area of applicability, audit, reporting |
| [`vignette("simulation-study")`](https://olawaleawe.github.io/spatML/articles/simulation-study.md) | Simulation study of cross-validation designs |

## Validation against established software

The test suite checks `spatML` against reference implementations:
Moran’s I, local Moran’s I (total and conditional randomisation),
Getis-Ord statistics and empirical Bayes rates against **spdep**;
spatial lag and error models, standard errors and impacts against
**spatialreg**; empirical variograms and ordinary and universal kriging
against **gstat**; Poisson point process regression against
**spatstat.model**; Clark-Evans tests against **spatstat**. Shapley
values and LIME coefficients are checked against the exact values for
linear models.

## Demonstration data

| Dataset | Type | Description |
|----|----|----|
| `nc_sids` | Areal (100 polygons) | SIDS deaths and births in North Carolina counties |
| `meuse_soil` | Geostatistical (155 points) | Heavy metals and covariates in the Meuse floodplain |
| `meuse_grid` | Prediction grid (3103 points) | Covariates on a 40 m grid |
| `redwood_saplings` | Point pattern (62 points) | Clustered redwood saplings |

## Citation

``` r

citation("spatML")
```

Awe, O. (2026). *spatML: Spatial Statistics and Machine Learning in R*.
R package version 0.1.0. <https://github.com/Olawaleawe/spatML>

## License

GPL (\>= 3)
