# spatml

**Spatial Statistics and Machine Learning in Python**

*From Spatial Statistics to Explainable and Responsible Geospatial AI*

`spatml` takes a spatial analysis from exploratory statistics, through spatial
statistical models, to machine learning that is spatially validated, explained in
geographic terms and audited for fairness, uncertainty and applicability. It is the
Python companion of the R package [spatML](https://github.com/Olawaleawe/spatML)
(same methods, same demonstration data, numerically verified against it) and adds a
library of advanced visualisations.

```bash
pip install spatml                 # core
pip install "spatml[all]"          # + plotly (interactive maps), xgboost, lightgbm
```

## What it covers

| Component | Functions |
|---|---|
| Data | `load_nc_sids`, `load_meuse_soil`, `load_meuse_grid`, `load_redwood_saplings` |
| Neighbourhoods and weights | `neighbors` (queen, rook, knn, distance), `weights` (W, B, C), `spatial_lag` |
| Spatial autocorrelation | `moran`, `local_moran` (LISA), `getis_ord` (Gi, Gi*) |
| Disease mapping | `disease` (SMR, exact intervals), `smooth` (empirical Bayes), `bym2` (BYM2, Besag, iid; Laplace approximation, PC prior) |
| Spatial regression | `sar` (lag and error models, impacts), `gwr` (CV or AICc bandwidth) |
| Geostatistics | `variogram`, `fit_variogram`, `krige` (ordinary and universal), `krige_cv`, `make_grid` |
| SPDE models | `mesh`, `spde` (Matérn field on a finite-element mesh, sparse ML) |
| Point patterns | `ppp`, `kde`, `ripley` (K and L with envelopes), `clark_evans`, `ppm`, `simulate` |
| Spatial ML | `spatial_ml` (13 learners or any scikit-learn estimator), `folds` (block, cluster, environmental, random), buffered leave-one-out, `evaluate`, `compare`, `features` |
| Explainable AI | `importance`, `explain` (Shapley values with global or **local spatial** background), `lime` (spatial LIME), `local_importance` |
| Responsible AI | `conformal` (spatially weighted intervals), `aoa` (area of applicability), `ffs` (forward feature selection), `fairness`, `diagnostics`, `audit` |
| Visualisation | `spatml.viz` (see the gallery below) |

## Quick start

```python
import numpy as np
import spatml as sm
from spatml import viz

viz.set_theme()

# Areal data: clusters and Bayesian disease mapping
nc = sm.load_nc_sids()
nc["rate"] = 1000 * nc.SID74 / nc.BIR74
w = sm.weights(nc)                                   # queen contiguity, row standardised
print(sm.moran(nc, w, var="rate"))
lisa = sm.local_moran(nc, w, var="rate", seed=1)
viz.lisa_dashboard(lisa, nc, w, "rate")

fit = sm.bym2("SID74 ~ nwprop74", nc, population="BIR74", seed=1)
print(fit)
viz.bym2_panel(fit)

# Geostatistics: variogram, kriging and an SPDE model
ms = sm.load_meuse_soil()
ms["lzinc"] = np.log(ms.zinc)
grid = sm.load_meuse_grid()
v = sm.variogram(ms, "lzinc ~ 1")
vf = sm.fit_variogram(v, "auto")
kr = sm.krige(ms, "lzinc ~ 1", grid, vf)
viz.value_by_alpha(kr, "pred", "se", points=ms)      # opacity shows certainty

# Spatial machine learning, explained and audited
m = sm.spatial_ml("lzinc ~ dist + ffreq + soil + x + y", ms, "rf",
                  validation="block", seed=1)
e = sm.explain(m, background="local", seed=1)       # geographic Shapley values
viz.shap_maps(e)
audit = sm.audit(m, group="soil", newdata=grid, seed=1)
print(audit)
viz.audit_dashboard(audit)
```

Formulas follow the R style: `"y ~ a + b"`, `"y ~ ."`, `"y ~ 1"` and transformed
terms such as `"y ~ np.sqrt(dist)"`. Text and categorical columns are coded as
indicator variables automatically.

## Visual gallery

All figures are produced by `examples/gallery.py`.

| | |
|---|---|
| ![Choropleth](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/01_choropleth_natural_breaks.png) Classified choropleth with natural breaks and a histogram legend | ![Bivariate](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/02_bivariate_choropleth.png) Bivariate choropleth |
| ![LISA](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/03_lisa_dashboard.png) LISA dashboard: clusters, significance and Moran scatterplot | ![Funnel](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/05_disease_maps_funnel.png) SMR, empirical Bayes and a funnel plot |
| ![BYM2](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/06_bym2_panel.png) BYM2: risk, exceedance, effect and uncertainty | ![VbA](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/10_kriging_value_by_alpha.png) Value-by-alpha uncertainty map |
| ![GWR](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/11_gwr_significance_masked.png) GWR coefficients with significance masking | ![Kriging](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/09_kriging_panel.png) Kriging prediction (hillshade) and standard error |
| ![SHAP](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/19_shap_maps.png) Spatial Shapley maps | ![Waterfall](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/21_shap_waterfall.png) Shapley waterfall for one location |
| ![AOA](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/24_area_of_applicability.png) Area of applicability | ![Audit](https://raw.githubusercontent.com/Olawaleawe/spatML/main/python/docs/gallery/26_audit_dashboard.png) Responsible-AI audit dashboard |

Other figures: Getis-Ord hot spots, variogram with nugget, sill and range marked,
SPDE mesh and surface, 3-D surfaces, kernel intensity, Ripley's L envelope, CV fold
maps, observed-versus-predicted and calibration plots, SHAP beeswarm and dependence
plots, locally dominant feature maps, conformal interval-width maps, fairness dot
plots, model comparison and a model dashboard. `viz.interactive_map`,
`viz.interactive_lisa` and `viz.surface_3d` give interactive plotly versions.

## Correspondence with the R package

| R (spatML) | Python (spatml) |
|---|---|
| `spat_neighbors`, `spat_weights`, `spat_lag` | `neighbors`, `weights`, `spatial_lag` |
| `spat_moran`, `spat_local`, `spat_getis` | `moran`, `local_moran`, `getis_ord` |
| `spat_disease`, `spat_smooth`, `spat_bym2` | `disease`, `smooth`, `bym2` |
| `spat_sar`, `spat_gwr` | `sar`, `gwr` |
| `spat_variogram`, `spat_varfit`, `spat_krige`, `spat_krige_cv` | `variogram`, `fit_variogram`, `krige`, `krige_cv` |
| `spat_mesh`, `spat_spde` | `mesh`, `spde` |
| `spat_ppp`, `spat_kde`, `spat_ripley`, `spat_nearest`, `spat_ppm` | `ppp`, `kde`, `ripley`, `clark_evans`, `ppm` |
| `spat_ml`, `spat_folds`, `spat_compare`, `spat_features` | `spatial_ml`, `folds`, `compare`, `features` |
| `spat_importance`, `spat_explain`, `spat_lime`, `spat_local_importance` | `importance`, `explain`, `lime`, `local_importance` |
| `spat_conformal`, `spat_aoa`, `spat_ffs`, `spat_fairness`, `spat_audit` | `conformal`, `aoa`, `ffs`, `fairness`, `audit` |

The test suite checks Moran's I, LISA, Getis-Ord, empirical Bayes rates, BYM2,
SAR, GWR, variograms, kriging, SPDE and point-pattern results against values
computed with the R package.

## Citation

Awe, O. O. (2026). *spatml: Spatial Statistics and Machine Learning in Python*
(version 0.1.0). https://pypi.org/project/spatml/

## Licence

GPL (>= 3), as for the R package.
