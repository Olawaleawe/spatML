# Fit a theoretical variogram model

Fits exponential, spherical or Gaussian variogram models (with nugget)
to an empirical variogram by weighted least squares with Cressie's
weights \\N(h)/\gamma(h;\theta)^2\\.

## Usage

``` r
spat_varfit(
  v,
  model = c("exponential", "spherical", "gaussian", "auto"),
  start = NULL,
  fix_nugget = NULL
)
```

## Arguments

- v:

  A `spat_variogram` object.

- model:

  `"exponential"`, `"spherical"`, `"gaussian"`, or `"auto"` to fit all
  three and keep the one with the smallest weighted sum of squares.

- start:

  Optional named vector of starting values (`nugget`, `psill`, `range`).

- fix_nugget:

  Optional fixed nugget value.

## Value

An object of class `spat_varfit` with the model name, estimated
parameters (`nugget`, `psill`, `range`), the effective (practical)
range, the weighted sum of squares and the empirical variogram.

## Details

Parameterisations follow gstat: exponential \\c_0 + c_1(1 - e^{-h/a})\\,
spherical \\c_0 + c_1(1.5h/a - 0.5(h/a)^3)\\ for \\h\<a\\, and Gaussian
\\c_0 + c_1(1 - e^{-(h/a)^2})\\.

## References

Cressie, N. (1985). Fitting variogram models by weighted least squares.
*Mathematical Geology*, 17, 563-586.

## Examples

``` r
v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
fit <- spat_varfit(v, model = "auto")
fit
#> <Fitted variogram model>
#>   Model           : spherical
#>   Nugget          : 0.05439
#>   Partial sill    : 0.5846
#>   Range parameter : 900.1 (effective range 900.1)
#>   Nugget/sill     : 0.085
#>   Weighted SSE    : 24.1
#>   Candidate models (weighted SSE):
#>     exponential  42.02
#>     spherical    24.1
#>     gaussian     28.22
plot(fit)
```
