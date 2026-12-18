# Empirical semivariogram

Estimates the empirical semivariogram with the classical Matheron
estimator \\\hat\gamma(h) = \frac{1}{2N(h)}\sum (z_i - z_j)^2\\. If the
formula contains covariates, the variogram of ordinary least squares
residuals is returned (useful before universal kriging).

## Usage

``` r
spat_variogram(x, formula, cutoff = NULL, width = NULL)
```

## Arguments

- x:

  An `sf` object of points.

- formula:

  A formula such as `log(zinc) ~ 1` or `log(zinc) ~ sqrt(dist)`.

- cutoff:

  Maximum distance considered. Defaults to one third of the bounding box
  diagonal.

- width:

  Width of the distance bins. Defaults to `cutoff / 15`.

## Value

A data frame of class `spat_variogram` with columns `np` (number of
pairs), `dist` (mean distance in the bin) and `gamma` (semivariance).

## Examples

``` r
v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
v
#>     np       dist     gamma
#> 1   57   79.29244 0.1234479
#> 2  299  163.97367 0.2162185
#> 3  419  267.36483 0.3027859
#> 4  457  372.73542 0.4121448
#> 5  547  478.47670 0.4634128
#> 6  533  585.34058 0.5646933
#> 7  574  693.14526 0.5689683
#> 8  564  796.18365 0.6186769
#> 9  589  903.14650 0.6471479
#> 10 543 1011.29177 0.6915705
#> 11 500 1117.86235 0.7033984
#> 12 477 1221.32810 0.6038770
#> 13 452 1329.16407 0.6517158
#> 14 457 1437.25620 0.5665318
#> 15 415 1543.20248 0.5748227
plot(v)
```
