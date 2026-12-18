# Map Shapley explanations

Maps the contribution of one or more predictors to the model predictions
across space, the core visual of spatially explainable machine learning:
it shows not only whether a variable matters, but where.

## Usage

``` r
spat_xai_map(
  explanation,
  features = NULL,
  type = c("shap", "value"),
  point_size = 2
)
```

## Arguments

- explanation:

  A `spat_explain` or `spat_lime` object computed on `sf` data.

- features:

  Feature(s) to map. Defaults to the most important one. Several
  features are shown as facets on a common scale.

- type:

  `"shap"` for contributions or `"value"` for the raw feature values.

- point_size:

  Point size for point data.

## Value

A `ggplot` object.

## Examples

``` r
m <- spat_ml(log(zinc) ~ elev + sqrt(dist), meuse_soil, "lm",
             validation = "none")
ex <- spat_explain(m, nsim = 20, seed = 1)
spat_xai_map(ex, c("elev", "dist"))
```
