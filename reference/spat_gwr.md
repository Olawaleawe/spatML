# Geographically weighted regression

Fits a geographically weighted regression (GWR) in which regression
coefficients vary smoothly over space, estimated by kernel-weighted
least squares at every location. The bandwidth is chosen by
leave-one-out cross-validation or corrected AIC when not supplied.

## Usage

``` r
spat_gwr(
  formula,
  data,
  bandwidth = NULL,
  kernel = c("bisquare", "gaussian", "exponential", "tricube"),
  adaptive = TRUE,
  criterion = c("CV", "AICc")
)
```

## Arguments

- formula:

  Model formula.

- data:

  An `sf` object.

- bandwidth:

  Bandwidth: number of nearest neighbours if `adaptive = TRUE`,
  otherwise a distance. Selected automatically when `NULL`.

- kernel:

  `"bisquare"`, `"gaussian"`, `"exponential"` or `"tricube"`.

- adaptive:

  Logical; adaptive (nearest neighbour) or fixed bandwidth.

- criterion:

  Bandwidth selection criterion: `"CV"` or `"AICc"`.

## Value

An object of class `spat_gwr` with local coefficients, standard errors
and t-values (as an `sf` object), local R-squared, the bandwidth,
effective number of parameters, AICc and the AICc of the global OLS
model.

## References

Fotheringham, A. S., Brunsdon, C. and Charlton, M. (2002).
*Geographically Weighted Regression*. Wiley.

## Examples

``` r
g <- spat_gwr(log(zinc) ~ sqrt(dist) + elev, meuse_soil)
g
#> <Geographically weighted regression>
#>   Formula   : log(zinc) ~ sqrt(dist) + elev   n = 155
#>   Kernel    : bisquare, adaptive bandwidth = 33 neighbours (CV)
#>   Effective number of parameters: 28.23
#>   R2 = 0.8474   AICc = 119.053 (global OLS AICc = 147.352)
#>   Summary of local coefficients (global OLS in last column):
#>                min      q1  median      q3      max  global
#> Intercept   6.3050  7.7300  8.7420  9.2100 10.12000  8.6420
#> sqrt.dist. -2.8090 -2.5230 -2.0180 -1.6030  0.87440 -1.9780
#> elev       -0.4476 -0.3222 -0.2533 -0.1123 -0.01048 -0.2322
plot(g)
```
