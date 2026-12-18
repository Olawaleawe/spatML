# Plot methods for spatML objects

All spatML result objects have a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method that
returns a ggplot2 object, so figures can be modified with the usual `+`
syntax (themes, labels, scales) and saved with
[`ggsave`](https://ggplot2.tidyverse.org/reference/ggsave.html).

## Usage

``` r
# S3 method for class 'spat_moran'
plot(x, ...)

# S3 method for class 'spat_local'
plot(x, ...)

# S3 method for class 'spat_getis'
plot(x, ...)

# S3 method for class 'spat_disease'
plot(x, type = c("both", "smr", "eb"), ...)

# S3 method for class 'spat_variogram'
plot(x, ...)

# S3 method for class 'spat_varfit'
plot(x, ...)

# S3 method for class 'spat_krige'
plot(x, what = c("pred", "se"), ...)

# S3 method for class 'spat_ppp'
plot(x, ...)

# S3 method for class 'spat_kde'
plot(x, points = TRUE, ...)

# S3 method for class 'spat_ripley'
plot(x, ...)

# S3 method for class 'spat_ppm'
plot(x, ...)

# S3 method for class 'spat_fairness'
plot(x, metric = NULL, ...)

# S3 method for class 'spat_diagnostics'
plot(x, ...)

# S3 method for class 'spat_ml'
plot(x, ...)

# S3 method for class 'spat_compare'
plot(x, metric = NULL, ...)

# S3 method for class 'spat_gwr'
plot(x, terms = NULL, ...)

# S3 method for class 'spat_folds'
plot(x, ...)

# S3 method for class 'spat_importance'
plot(x, ...)

# S3 method for class 'spat_explain'
plot(x, type = c("summary", "dependence"), feature = NULL, ...)

# S3 method for class 'spat_aoa'
plot(x, type = c("aoa", "di"), ...)

# S3 method for class 'spat_ffs'
plot(x, ...)

# S3 method for class 'spat_local_importance'
plot(x, feature = NULL, ...)
```

## Arguments

- x:

  An object produced by a spatML function.

- ...:

  Unused.

- type:

  For `spat_disease`: `"both"`, `"smr"` or `"eb"`. For `spat_explain`:
  `"summary"` (Shapley summary plot) or `"dependence"`. For `spat_aoa`:
  `"aoa"` (inside/outside map) or `"di"` (dissimilarity index).

- what:

  For `spat_krige`: `"pred"` (predictions) or `"se"` (kriging standard
  errors).

- points:

  For `spat_kde`: overlay the points.

- metric:

  For `spat_compare` and `spat_fairness`: the metric to display.

- terms:

  For `spat_gwr`: coefficients to map (default: all except the
  intercept; several terms are standardised to a common scale).

- feature:

  For `spat_explain` dependence plots: the feature to show (default: the
  most important). For `spat_local_importance`: a feature whose local
  share of importance is mapped (default: map the locally dominant
  feature).

## Value

A `ggplot` object.

## Examples

``` r
v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
plot(spat_varfit(v, "spherical"))

plot(spat_disease(nc_sids, "SID74", population = "BIR74"), type = "eb")
```
