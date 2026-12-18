# Geostatistics and point pattern analysis

``` r

library(spatML)
```

## Part I. Geostatistics: heavy metals in the Meuse floodplain

`meuse_soil` holds topsoil zinc concentrations at 155 locations in a
floodplain of the river Meuse; `meuse_grid` is a 40 m grid covering the
study area. Zinc is strongly right skewed, so we model it on the log
scale.

``` r

spat_explore(meuse_soil, vars = c("zinc", "dist", "elev"))
#> <spatML exploratory summary>
#>  variable   n missing   mean      sd    min  median     max skewness moran_I
#>      zinc 155       0 470.00 367.000 113.00 326.000 1840.00    1.470   0.444
#>      dist 155       0   0.24   0.198   0.00   0.212    0.88    0.836   0.780
#>      elev 155       0   8.17   1.060   5.18   8.180   10.50   -0.255   0.435
#>   moran_p sig
#>  3.49e-26 ***
#>  6.92e-75 ***
#>  5.86e-25 ***
#> Moran's I: randomisation p-value; *** <0.001 ** <0.01 * <0.05 . <0.1
spat_map(meuse_soil, "zinc", palette = "magma", title = "Topsoil zinc (ppm)")
```

![](geostatistics_files/figure-html/unnamed-chunk-2-1.png)

### Empirical and fitted variograms

The semivariogram describes how dissimilarity grows with distance.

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

![](geostatistics_files/figure-html/unnamed-chunk-3-1.png)

`model = "auto"` fits exponential, spherical and Gaussian models by
weighted least squares and keeps the best. The nugget-to-sill ratio
measures the share of short-range or measurement variation, and the
effective range is the distance beyond which observations are
practically uncorrelated.

### Ordinary kriging

``` r

ok <- spat_krige(meuse_soil, log(zinc) ~ 1, meuse_grid, fit)
plot(ok)
```

![](geostatistics_files/figure-html/unnamed-chunk-4-1.png)

``` r

plot(ok, what = "se")
```

![](geostatistics_files/figure-html/unnamed-chunk-4-2.png)

Kriging standard errors are small near observations and grow in gaps, a
direct, honest picture of prediction uncertainty.

### Universal kriging with a covariate

Zinc is deposited by floods, so concentrations fall with distance from
the river. Universal kriging models this trend and kriges the residuals.

``` r

vr <- spat_variogram(meuse_soil, log(zinc) ~ sqrt(dist))
fr <- spat_varfit(vr, "exponential")
uk <- spat_krige(meuse_soil, log(zinc) ~ sqrt(dist), meuse_grid, fr)
plot(uk)
```

![](geostatistics_files/figure-html/unnamed-chunk-5-1.png)

### Comparing the two by leave-one-out cross-validation

``` r

rbind(ordinary = attr(spat_krige_cv(meuse_soil, log(zinc) ~ 1, fit), "metrics"),
      universal = attr(spat_krige_cv(meuse_soil, log(zinc) ~ sqrt(dist), fr),
                       "metrics"))
#>                RMSE       MAE            ME      MSDR
#> ordinary  0.3924069 0.2926933 -8.963739e-05 0.8065823
#> universal 0.3773576 0.2692433 -3.079488e-03 1.1123229
```

`MSDR`, the mean squared standardised residual, should be close to one
if the kriging variances are well calibrated.

## Part II. Point patterns: California redwood saplings

``` r

pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
pp
#> <spatML point pattern>
#>   Points    : 62
#>   Window    : [0, 1] x [0, 1]
#>   Area      : 1
#>   Intensity : 62 points per unit area
```

### Intensity

``` r

plot(spat_kde(pp, bandwidth = 0.06))
```

![](geostatistics_files/figure-html/unnamed-chunk-8-1.png)

The kernel estimate is edge corrected exactly for the rectangular
window, so intensity is not underestimated along the borders.

### Testing for complete spatial randomness

``` r

spat_nearest(pp)
#> 
#>  Clark-Evans test of complete spatial randomness
#> 
#> data:  point pattern with 62 points
#> R = 0.61865, z = -5.7445, p-value = 9.221e-09
#> alternative hypothesis: two.sided
#> sample estimates:
#>     mean_nn expected_nn 
#>  0.03928432  0.06350006
```

The Clark-Evans ratio well below one indicates clustering. Ripley’s L
function shows at which spatial scales the clustering occurs; the grey
band is a Monte Carlo envelope under complete spatial randomness.

``` r

rk <- spat_ripley(pp, nsim = 99, seed = 1)
plot(rk)
```

![](geostatistics_files/figure-html/unnamed-chunk-10-1.png)

The L function leaves the envelope at short distances, consistent with
saplings growing in clusters around parent trees.

### Point process regression

[`spat_ppm()`](https://olawaleawe.github.io/spatML/reference/spat_ppm.md)
models the log intensity as a function of location and covariates
(Berman-Turner quadrature). Here we test for a large-scale trend and for
an effect of a hypothetical covariate, distance from the plot centre.

``` r

fit <- spat_ppm(pp, ~ x + y + dcentre,
                covariates = list(dcentre = function(x, y)
                  sqrt((x - 0.5)^2 + (y - 0.5)^2)))
fit
#> <Poisson point process regression (Berman-Turner)>
#>   Trend: ~x + y + dcentre   points = 62, dummy grid = 64 x 64
#>         term estimate std_error       z   p_value sig
#>  (Intercept)  4.35700    0.4694  9.2830 1.648e-20 ***
#>            x  0.32710    0.4625  0.7073 4.794e-01    
#>            y -0.05091    0.4607 -0.1105 9.120e-01    
#>      dcentre -1.00100    0.8770 -1.1410 2.537e-01    
#>   Coefficients are on the log-intensity scale.
plot(fit)
```

![](geostatistics_files/figure-html/unnamed-chunk-11-1.png)
