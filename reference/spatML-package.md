# spatML: Spatial Statistics and Machine Learning

From spatial statistics to explainable and responsible geospatial AI.
spatML provides a consistent `spat_*` interface organised in eight
components.

## 1. Spatial data management and exploration

[`spat_data`](https://olawaleawe.github.io/spatML/reference/spat_data.md),
[`spat_check`](https://olawaleawe.github.io/spatML/reference/spat_check.md),
[`spat_crs`](https://olawaleawe.github.io/spatML/reference/spat_crs.md),
[`spat_missing`](https://olawaleawe.github.io/spatML/reference/spat_missing.md),
[`spat_explore`](https://olawaleawe.github.io/spatML/reference/spat_explore.md),
[`spat_map`](https://olawaleawe.github.io/spatML/reference/spat_map.md),
[`spat_simulate`](https://olawaleawe.github.io/spatML/reference/spat_simulate.md).

## 2. Areal and lattice data analysis

[`spat_neighbors`](https://olawaleawe.github.io/spatML/reference/spat_neighbors.md),
[`spat_weights`](https://olawaleawe.github.io/spatML/reference/spat_weights.md),
[`spat_lag`](https://olawaleawe.github.io/spatML/reference/spat_lag.md),
[`spat_moran`](https://olawaleawe.github.io/spatML/reference/spat_moran.md),
[`spat_moran_plot`](https://olawaleawe.github.io/spatML/reference/spat_moran_plot.md),
[`spat_local`](https://olawaleawe.github.io/spatML/reference/spat_local.md),
[`spat_getis`](https://olawaleawe.github.io/spatML/reference/spat_getis.md),
[`spat_disease`](https://olawaleawe.github.io/spatML/reference/spat_disease.md),
[`spat_smooth`](https://olawaleawe.github.io/spatML/reference/spat_smooth.md),
[`spat_sar`](https://olawaleawe.github.io/spatML/reference/spat_sar.md)
(spatial lag and error regression),
[`spat_gwr`](https://olawaleawe.github.io/spatML/reference/spat_gwr.md)
(geographically weighted regression).

## 3. Geostatistical modelling

[`spat_variogram`](https://olawaleawe.github.io/spatML/reference/spat_variogram.md),
[`spat_varfit`](https://olawaleawe.github.io/spatML/reference/spat_varfit.md),
[`spat_krige`](https://olawaleawe.github.io/spatML/reference/spat_krige.md),
[`spat_krige_cv`](https://olawaleawe.github.io/spatML/reference/spat_krige_cv.md),
[`spat_grid`](https://olawaleawe.github.io/spatML/reference/spat_grid.md).

## 4. Spatial point pattern analysis

[`spat_ppp`](https://olawaleawe.github.io/spatML/reference/spat_ppp.md),
[`spat_kde`](https://olawaleawe.github.io/spatML/reference/spat_kde.md),
[`spat_ripley`](https://olawaleawe.github.io/spatML/reference/spat_ripley.md),
[`spat_nearest`](https://olawaleawe.github.io/spatML/reference/spat_nearest.md),
[`spat_ppm`](https://olawaleawe.github.io/spatML/reference/spat_ppm.md).

## 5. Spatial machine learning

[`spat_learners`](https://olawaleawe.github.io/spatML/reference/spat_learners.md),
[`spat_features`](https://olawaleawe.github.io/spatML/reference/spat_features.md),
[`spat_ml`](https://olawaleawe.github.io/spatML/reference/spat_ml.md),
[`predict.spat_ml`](https://olawaleawe.github.io/spatML/reference/predict.spat_ml.md),
[`spat_ffs`](https://olawaleawe.github.io/spatML/reference/spat_ffs.md).

## 6. Explainable spatial AI

[`spat_importance`](https://olawaleawe.github.io/spatML/reference/spat_importance.md),
[`spat_explain`](https://olawaleawe.github.io/spatML/reference/spat_explain.md)
(Shapley values with global or spatially local reference),
[`spat_lime`](https://olawaleawe.github.io/spatML/reference/spat_lime.md)
(spatial local surrogates),
[`spat_local_importance`](https://olawaleawe.github.io/spatML/reference/spat_local_importance.md)
(geographically varying importance),
[`spat_xai_map`](https://olawaleawe.github.io/spatML/reference/spat_xai_map.md).

## 7. Spatial validation and model diagnostics

[`spat_folds`](https://olawaleawe.github.io/spatML/reference/spat_folds.md),
[`spat_evaluate`](https://olawaleawe.github.io/spatML/reference/spat_evaluate.md),
[`spat_compare`](https://olawaleawe.github.io/spatML/reference/spat_compare.md),
[`spat_diagnostics`](https://olawaleawe.github.io/spatML/reference/spat_diagnostics.md),
[`spat_fairness`](https://olawaleawe.github.io/spatML/reference/spat_fairness.md),
[`spat_conformal`](https://olawaleawe.github.io/spatML/reference/spat_conformal.md),
[`spat_aoa`](https://olawaleawe.github.io/spatML/reference/spat_aoa.md),
[`spat_audit`](https://olawaleawe.github.io/spatML/reference/spat_audit.md).

## 8. Publication-ready research and reporting

[`spat_report`](https://olawaleawe.github.io/spatML/reference/spat_report.md),
[`spat_reproducibility`](https://olawaleawe.github.io/spatML/reference/spat_reproducibility.md),
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
returning ggplot2 objects
([spatML-plots](https://olawaleawe.github.io/spatML/reference/spatML-plots.md)).

## Demonstration data

[`nc_sids`](https://olawaleawe.github.io/spatML/reference/nc_sids.md)
(areal disease data),
[`meuse_soil`](https://olawaleawe.github.io/spatML/reference/meuse_soil.md)
and
[`meuse_grid`](https://olawaleawe.github.io/spatML/reference/meuse_grid.md)
(geostatistical data), and
[`redwood_saplings`](https://olawaleawe.github.io/spatML/reference/redwood_saplings.md)
(point pattern).

## See also

Useful links:

- <https://github.com/Olawaleawe/spatML>

- Report bugs at <https://github.com/Olawaleawe/spatML/issues>

## Author

**Maintainer**: Olawale Awe <olawaleawe@gmail.com>
([ORCID](https://orcid.org/0000-0002-0442-4519)) \[copyright holder\]
