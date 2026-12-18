# Leave-one-out cross-validation of kriging

Leave-one-out cross-validation of kriging

## Usage

``` r
spat_krige_cv(x, formula, model)
```

## Arguments

- x:

  An `sf` object of observed points.

- formula:

  Model formula, e.g. `log(zinc) ~ 1` or `log(zinc) ~ sqrt(dist)`.

- model:

  A `spat_varfit` object (the variogram of the response for ordinary
  kriging, of the residuals for universal kriging).

## Value

A data frame with `observed`, `pred`, `var`, `residual` and `zscore`,
and attribute `metrics` (RMSE, MAE, mean error, mean squared z-score).

## Examples

``` r
v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
cv <- spat_krige_cv(meuse_soil, log(zinc) ~ 1, spat_varfit(v, "spherical"))
attr(cv, "metrics")
#>          RMSE           MAE            ME          MSDR 
#>  3.924069e-01  2.926933e-01 -8.963739e-05  8.065823e-01 
```
