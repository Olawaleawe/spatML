# Simulate spatially autocorrelated data

Generates data for simulation studies, teaching and benchmarking: random
locations in the unit square, two covariates (one spatially smooth, one
unstructured) and a response equal to a linear predictor plus a Gaussian
random field with exponential covariance and a nugget. A binary response
can be produced by thresholding.

## Usage

``` r
spat_simulate(
  n = 300,
  range = 0.15,
  sill = 1,
  nugget = 0.2,
  beta = c(0, 1, 0.5),
  binary = FALSE,
  coords = NULL,
  seed = NULL
)
```

## Arguments

- n:

  Number of locations.

- range:

  Range parameter of the exponential covariance (in units of the unit
  square).

- sill:

  Partial sill (variance of the spatial field).

- nugget:

  Nugget variance (unstructured noise).

- beta:

  Coefficients for the intercept, `x1` and `x2`.

- binary:

  Logical; if `TRUE` the response is the indicator that the latent
  continuous response exceeds its median.

- coords:

  Optional two-column matrix of locations (overrides `n`).

- seed:

  Optional random seed.

## Value

An `sf` object (no CRS) with columns `y`, `x1`, `x2`, `field` (the
simulated spatial effect) and coordinates `cx`, `cy`.

## Examples

``` r
sim <- spat_simulate(n = 200, range = 0.2, seed = 1)
spat_map(sim, "y")
```
