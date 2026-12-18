# Predict from a spatial machine learning model

Predict from a spatial machine learning model

## Usage

``` r
# S3 method for class 'spat_ml'
predict(
  object,
  newdata,
  interval = c("none", "conformal", "quantile"),
  level = 0.9,
  type = c("prob", "class"),
  threshold = 0.5,
  ...
)
```

## Arguments

- object:

  A `spat_ml` object.

- newdata:

  An `sf` object or data frame with the predictors. If missing, fitted
  values for the training data are returned.

- interval:

  `"none"`, `"conformal"` (distribution-free intervals from spatially
  cross-validated residuals, see
  [`spat_conformal`](https://olawaleawe.github.io/spatML/reference/spat_conformal.md))
  or `"quantile"` (requires a ranger model fitted with
  `quantreg = TRUE`).

- level:

  Coverage of the prediction interval.

- type:

  For classification, `"prob"` (probability of the event class) or
  `"class"`.

- threshold:

  Probability threshold for `type = "class"`.

- ...:

  Passed to
  [`spat_conformal`](https://olawaleawe.github.io/spatML/reference/spat_conformal.md).

## Value

A numeric vector of predictions (or a factor of classes), or a data
frame with `fit`, `lwr` and `upr` for intervals.

## Examples

``` r
m <- spat_ml(log(zinc) ~ sqrt(dist) + ffreq, meuse_soil, algorithm = "lm",
             validation = "block", seed = 1)
predict(m, meuse_grid[1:5, ])
#> [1] 7.029868 7.029868 6.779329 6.557427 7.029868
predict(m, meuse_grid[1:5, ], interval = "conformal")
#> Simple feature collection with 5 features and 4 fields
#> Geometry type: POINT
#> Dimension:     XY
#> Bounding box:  xmin: 181100 ymin: 333660 xmax: 181220 ymax: 333740
#> Projected CRS: Amersfoort / RD New
#>        fit      lwr      upr    width              geometry
#> 1 7.029868 6.345930 7.713805 1.367875 POINT (181180 333740)
#> 2 7.029868 6.345930 7.713805 1.367875 POINT (181140 333700)
#> 3 6.779329 6.095392 7.463266 1.367875 POINT (181180 333700)
#> 4 6.557427 5.873490 7.241365 1.367875 POINT (181220 333700)
#> 5 7.029868 6.345930 7.713805 1.367875 POINT (181100 333660)
```
