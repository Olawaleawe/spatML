# Ordinary and universal kriging

Predicts a spatially continuous variable at new locations from a fitted
variogram model, with kriging variances. A formula with only an
intercept gives ordinary kriging; covariates give universal kriging
(kriging with external drift).

## Usage

``` r
spat_krige(x, formula, newdata, model, block_size = 2000)
```

## Arguments

- x:

  An `sf` object of observed points.

- formula:

  Model formula, e.g. `log(zinc) ~ 1` or `log(zinc) ~ sqrt(dist)`.

- newdata:

  An `sf` object of prediction locations containing any covariates in
  `formula`.

- model:

  A `spat_varfit` object (the variogram of the response for ordinary
  kriging, of the residuals for universal kriging).

- block_size:

  Number of prediction locations solved at once (a memory and speed
  trade-off).

## Value

`newdata` with added columns `pred`, `var` and `se`, with class
`spat_krige`.

## Details

A global neighbourhood is used: all observations enter every prediction.
This is exact and fast for up to a few thousand observations.

## Examples

``` r
v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
fit <- spat_varfit(v, "spherical")
kr <- spat_krige(meuse_soil, log(zinc) ~ 1, meuse_grid, fit)
plot(kr)
```
