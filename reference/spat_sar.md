# Spatial lag and spatial error regression models

Fits simultaneous autoregressive (SAR) regression models by maximum
likelihood. The spatial lag model \\y = \rho W y + X\beta +
\varepsilon\\ captures spillovers of the outcome between neighbours; the
spatial error model \\y = X\beta + u,\\ u = \lambda W u + \varepsilon\\
captures spatially autocorrelated omitted factors.

## Usage

``` r
spat_sar(formula, data, w = NULL, model = c("lag", "error"))
```

## Arguments

- formula:

  Model formula.

- data:

  An `sf` object (or data frame with `w`).

- w:

  A `spat_weights` object; built automatically for `sf` input when
  `NULL`.

- model:

  `"lag"` or `"error"`.

## Value

An object of class `spat_sar` with the coefficient table, the spatial
parameter with its standard error, log-likelihood, AIC, a likelihood
ratio test against ordinary least squares, residuals, fitted values and,
for the lag model, direct, indirect and total impacts (LeSage and Pace
2009).

## Details

The log-determinant \\\log\|I - \rho W\|\\ is computed from the
eigenvalues of \\W\\, so the method suits up to a few thousand areas.
Standard errors are asymptotic, from the analytical information matrix
(Anselin 1988), as in spatialreg.

## References

Anselin, L. (1988). *Spatial Econometrics: Methods and Models*. Kluwer.
LeSage, J. and Pace, R. K. (2009). *Introduction to Spatial
Econometrics*. CRC Press.

## Examples

``` r
nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
lag <- spat_sar(rate74 ~ nwprop74, nc_sids, model = "lag")
lag
#> <Spatial lag model (maximum likelihood)>
#>   Formula: rate74 ~ nwprop74   n = 100
#>         term estimate std_error     z   p_value sig
#>  (Intercept)   0.6154    0.2695 2.283 2.241e-02   *
#>     nwprop74   4.2330    0.7487 5.654 1.568e-08 ***
#>   rho = 0.0528 (SE 0.1330, z = 0.40, p = 0.692)
#>   LR test vs OLS: 0.150, p = 0.698
#>   logLik = -166.086, AIC = 340.173 (OLS AIC = 338.323)
#>   Residual Moran's I = 0.0445 (p = 0.195)
#>   Impacts (average effects):
#>      term direct indirect total
#>  nwprop74  4.236   0.2333 4.469
err <- spat_sar(rate74 ~ nwprop74, nc_sids, model = "error")
err$impacts
#> NULL
```
