# Spatial diagnostics of model residuals

Tests cross-validated residuals for remaining spatial autocorrelation
(Moran's I), which signals spatial structure the model has not captured,
and assesses calibration by regressing observed on predicted values
(ideal intercept 0 and slope 1).

## Usage

``` r
spat_diagnostics(object, w = NULL, nsim = 499, seed = NULL)
```

## Arguments

- object:

  A `spat_ml` object.

- w:

  Optional `spat_weights`; by default six nearest neighbours (points) or
  queen contiguity (polygons).

- nsim:

  Permutations for the Moran test.

- seed:

  Optional random seed.

## Value

An object of class `spat_diagnostics` with residuals, Moran's I test,
calibration intercept and slope, and metrics.

## Examples

``` r
m <- spat_ml(log(zinc) ~ elev, meuse_soil, "lm", validation = "block",
             seed = 1)
dg <- spat_diagnostics(m, nsim = 99, seed = 1)
dg
#> <spatML residual diagnostics>
#>   Calibration: observed = 0.182 + 0.968 x predicted
#>   Residual Moran's I = 0.4471 (z = 10.53, p = <2e-16; permutation p = 0.01)
#>   Residuals are spatially autocorrelated: consider spatial features,
#>   a spatial model, or kriging the residuals.
plot(dg)
```
