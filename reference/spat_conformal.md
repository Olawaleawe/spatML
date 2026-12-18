# Spatially weighted conformal prediction intervals

Distribution-free prediction intervals for any regression learner, built
from the absolute residuals of spatial cross-validation (which are
honest out-of-area errors). With `method = "global"` one interval width
is used everywhere (split conformal prediction). With `method = "local"`
the calibration residuals are weighted by their geographic proximity to
the prediction location (weighted conformal prediction, Tibshirani et
al. 2019), so intervals widen where the model is locally less accurate.

## Usage

``` r
spat_conformal(
  object,
  newdata = NULL,
  level = 0.9,
  method = c("local", "global"),
  k = 50,
  group = NULL
)
```

## Arguments

- object:

  A regression `spat_ml` object fitted with cross- validation.

- newdata:

  Locations to predict. If `NULL`, intervals are computed for the
  training observations in leave-one-out fashion (each observation's own
  residual is excluded) and empirical coverage is reported.

- level:

  Nominal coverage.

- method:

  `"local"` or `"global"`.

- k:

  Number of nearest calibration locations defining the adaptive Gaussian
  kernel bandwidth for `method = "local"`.

- group:

  Optional grouping (column name or vector) for coverage by group when
  `newdata` is `NULL`.

## Value

A data frame (an `sf` object if the input has geometry) with `fit`,
`lwr`, `upr` and `width`; when `newdata` is `NULL` also `observed` and
`covered`, with attributes `coverage`, `mean_width` and (if `group` is
given) `group_coverage`.

## References

Tibshirani, R. J., Foygel Barber, R., Candes, E. and Ramdas, A. (2019).
Conformal prediction under covariate shift. *Advances in Neural
Information Processing Systems*, 32. Lei, J., G'Sell, M., Rinaldo, A.,
Tibshirani, R. J. and Wasserman, L. (2018). Distribution-free predictive
inference for regression. *Journal of the American Statistical
Association*, 113, 1094-1111.

## Examples

``` r
m <- spat_ml(log(zinc) ~ sqrt(dist) + elev, meuse_soil, "lm",
             validation = "block", seed = 1)
ci <- spat_conformal(m, level = 0.9)
attr(ci, "coverage")
#> [1] 0.9354839
head(spat_conformal(m, newdata = meuse_soil[1:5, ]))
#> Simple feature collection with 5 features and 4 fields
#> Geometry type: POINT
#> Dimension:     XY
#> Bounding box:  xmin: 181025 ymin: 333330 xmax: 181307 ymax: 333611
#> Projected CRS: Amersfoort / RD New
#>        fit      lwr      upr    width              geometry
#> 1 6.732471 6.132428 7.332514 1.200086 POINT (181072 333611)
#> 2 6.801681 6.201638 7.401725 1.200086 POINT (181025 333558)
#> 3 6.195867 5.595823 6.795910 1.200086 POINT (181165 333537)
#> 4 6.002068 5.402025 6.602111 1.200086 POINT (181298 333484)
#> 5 5.863926 5.263883 6.463969 1.200086 POINT (181307 333330)
```
