# Poisson point process regression

Fits an inhomogeneous Poisson point process whose log intensity is a
linear function of the coordinates and of spatial covariates, using the
Berman-Turner quadrature approximation fitted as a weighted Poisson
generalised linear model.

## Usage

``` r
spat_ppm(x, trend = ~x + y, covariates = NULL, nd = 64)
```

## Arguments

- x:

  A `spat_ppp` object (or input accepted by
  [`spat_ppp`](https://olawaleawe.github.io/spatML/reference/spat_ppp.md)).

- trend:

  A one-sided formula for the log intensity in terms of `x`, `y` and the
  names of `covariates`, e.g. `~ x + y` or `~ poly(x, 2) + elevation`.

- covariates:

  A named list of functions `f(x, y)` returning covariate values at
  arbitrary locations.

- nd:

  Number of dummy points along each axis of the quadrature grid.

## Value

An object of class `spat_ppm` with the coefficient table (log-intensity
scale), the fitted `glm`, AIC and a function `intensity(x, y)`.

## References

Berman, M. and Turner, T. R. (1992). Approximating point process
likelihoods with GLIM. *Applied Statistics*, 41, 31-38. Baddeley, A. and
Turner, R. (2000). Practical maximum pseudolikelihood for spatial point
patterns. *Australian and New Zealand Journal of Statistics*, 42,
283-322.

## Examples

``` r
pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
fit <- spat_ppm(pp, ~ x + y)
fit
#> <Poisson point process regression (Berman-Turner)>
#>   Trend: ~x + y   points = 62, dummy grid = 64 x 64
#>         term estimate std_error       z   p_value sig
#>  (Intercept)  3.99700    0.3426 11.6700 1.831e-31 ***
#>            x  0.29840    0.4410  0.6766 4.986e-01    
#>            y -0.04646    0.4400 -0.1056 9.159e-01    
#>   Coefficients are on the log-intensity scale.
plot(fit)
```
