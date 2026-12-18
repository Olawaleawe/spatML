# Responsible spatial AI: fairness, uncertainty, applicability and auditing

A spatial model that is accurate on average can still be unreliable in
particular places, overconfident about its uncertainty, or applied to
conditions it has never seen. This vignette shows the tools `spatML`
provides to detect these problems before results are published or used
for decisions.

``` r

library(spatML)
rf <- spat_ml(log(zinc) ~ dist + ffreq + soil, meuse_soil, "ranger",
              validation = "cluster", seed = 1, num.trees = 300)
rf
#> <spatML model>
#>   Formula     : log(zinc) ~ dist + ffreq + soil
#>   Algorithm   : ranger
#>   Task        : regression
#>   Observations: 155
#>   Validation  : cluster, 5 folds
#>   Cross-validated performance:
#>     RMSE        0.4098
#>     MAE         0.3372
#>     R2          0.6756
#>     bias        -0.0167
#>     r           0.8309
#>     CCC         0.7848
```

## 1. Geographic fairness

Is the model equally accurate across soil types? Groups can be a column,
a vector, or a polygon layer joined spatially to the observations.

``` r

fa <- spat_fairness(rf, group = "soil")
fa
#> <spatML geographic fairness audit>
#>  group  n   RMSE    MAE    bias     R2
#>      1 97 0.4489 0.3683 -0.0763 0.5697
#>      2 46 0.3533 0.3024  0.1012 0.3474
#>      3 12 0.2493 0.2195  0.0132 0.4939
#> 
#>   Overall RMSE      : 0.4098
#>   RMSE ratio (max/min): 1.801   RMSE gap: 0.1996
#>   Bias range        : 0.1776
#>   Kruskal-Wallis, signed errors  : p = 0.0192
#>   Kruskal-Wallis, absolute errors: p = 0.118
plot(fa)
```

![](responsible-ai_files/figure-html/unnamed-chunk-2-1.png)

``` r

halves <- sf::st_make_grid(sf::st_as_sfc(sf::st_bbox(meuse_soil)), n = c(2, 1))
regions <- sf::st_sf(region = c("south-west", "north-east"), geometry = halves)
spat_fairness(rf, regions, group_col = "region")
#> <spatML geographic fairness audit>
#>       group  n   RMSE    MAE    bias     R2
#>  north-east 77 0.3708 0.3073  0.0412 0.7358
#>  south-west 78 0.4450 0.3668 -0.0739 0.6115
#> 
#>   Overall RMSE      : 0.4098
#>   RMSE ratio (max/min): 1.200   RMSE gap: 0.0742
#>   Bias range        : 0.1151
#>   Kruskal-Wallis, signed errors  : p = 0.0344
#>   Kruskal-Wallis, absolute errors: p = 0.204
```

## 2. Residual diagnostics

``` r

dg <- spat_diagnostics(rf, nsim = 199, seed = 1)
dg
#> <spatML residual diagnostics>
#>   Calibration: observed = -0.965 + 1.167 x predicted
#>   Residual Moran's I = 0.3266 (z = 7.73, p = 5.48e-15; permutation p = 0.005)
#>   Residuals are spatially autocorrelated: consider spatial features,
#>   a spatial model, or kriging the residuals.
plot(dg)
```

![](responsible-ai_files/figure-html/unnamed-chunk-4-1.png)

## 3. Prediction intervals that hold their promise

[`spat_conformal()`](https://olawaleawe.github.io/spatML/reference/spat_conformal.md)
builds distribution-free intervals for any learner from the residuals of
spatial cross-validation. The local version weights calibration
residuals by geographic proximity, so intervals adapt to regional
differences in accuracy. Called without new data, it reports the
empirical coverage, overall and by group.

``` r

for (m in c("global", "local")) {
  ci <- spat_conformal(rf, level = 0.9, method = m, group = "soil")
  cat(m, ": coverage", round(attr(ci, "coverage"), 3),
      " mean width", round(attr(ci, "mean_width"), 3), "\n")
  print(attr(ci, "group_coverage"))
}
#> global : coverage 0.903  mean width 1.41 
#>   group  n  coverage
#> 1     1 97 0.8659794
#> 2     2 46 0.9565217
#> 3     3 12 1.0000000
#> local : coverage 0.923  mean width 1.428 
#>   group  n  coverage
#> 1     1 97 0.8969072
#> 2     2 46 0.9565217
#> 3     3 12 1.0000000
```

``` r

pg <- cbind(meuse_grid, predict(rf, meuse_grid, interval = "conformal", level = 0.9))
spat_map(pg, "width", title = "Width of local 90% conformal interval",
         palette = "magma", point_size = 0.6)
```

![](responsible-ai_files/figure-html/unnamed-chunk-6-1.png)

## 4. Area of applicability

Predictions are only as trustworthy as the similarity between the
prediction location and the training data.
[`spat_aoa()`](https://olawaleawe.github.io/spatML/reference/spat_aoa.md)
computes the dissimilarity index and delineates the area of
applicability (Meyer and Pebesma 2021).

``` r

aoa <- spat_aoa(rf, meuse_grid)
aoa
#> <spatML area of applicability>
#>   Prediction locations : 3103
#>   DI threshold         : 0.2814
#>   Inside the AOA       : 96.2%
#>   DI range (new data)  : 0.000 to 0.768
plot(aoa)
```

![](responsible-ai_files/figure-html/unnamed-chunk-7-1.png)

## 5. The integrated audit

[`spat_audit()`](https://olawaleawe.github.io/spatML/reference/spat_audit.md)
runs all of these checks and summarises them in a scorecard of PASS and
FLAG results, ready for a methods section or a model card.

``` r

audit <- spat_audit(rf, group = "soil", newdata = meuse_grid, nsim = 199, seed = 1)
audit
#> <spatML integrated model audit>
#>   Status Check                                        Value                  Criterion
#>   PASS   Validation design                            cluster                spatial (block/cluster/environmental/buffered)
#>   PASS   Predictive skill (CV R2)                     0.676                  > 0
#>   FLAG   Residual spatial autocorrelation             I = 0.327, p = 5.5e-15 p >= 0.05
#>   PASS   Calibration slope                            1.167                  0.8 to 1.2
#>   FLAG   Fairness: RMSE ratio across groups           1.80                   <= 1.5
#>   PASS   Fairness: error differences (Kruskal-Wallis) p = 0.12               p >= 0.05
#>   PASS   Conformal interval coverage                  0.923                  within 0.05 of 0.90
#>   PASS   Coverage: worst group                        0.897 (1)              >= 0.80
#>   PASS   Area of applicability                        96.2% inside           >= 90%
#> 
#>   2 check(s) flagged.
```

Flags are prompts for action: residual autocorrelation suggests adding
spatial features or a spatial model, fairness flags call for reporting
accuracy by group, and a small area of applicability calls for more
representative sampling.

## 6. Reporting and reproducibility

``` r

spat_reproducibility(rf)
#> <spatML reproducibility record>
#>   Date      : 2026-12-18 17:00:35 UTC
#>   R         : R version 4.6.2 (2026-10-29)
#>   Platform  : x86_64-pc-linux-gnu
#>   Packages  : spatML 0.1.0, sf 1.1.4, ggplot2 4.0.5, ranger 0.18.0, xgboost 3.2.1.1, gbm 2.3.1, glmnet 5.2, e1071 1.7.17, nnet 7.3.21, mgcv 1.9.4, randomForest 4.7.1.2, rpart 4.1.27
#>   Call      : spat_ml(formula = log(zinc) ~ dist + ffreq + soil, data = meuse_soil, algorithm = "ranger", validation = "cluster", seed = 1, num.trees = 300)
#>   Seed      : 1
#>   Validation: cluster (5 folds, buffer 0)
```

[`spat_report()`](https://olawaleawe.github.io/spatML/reference/spat_report.md)
writes and renders an R Markdown report with the model, cross-validated
performance, the audit, fairness and explanations:

``` r

spat_report(rf, file = "zinc-model-report.html", fairness = fa,
            explanation = spat_explain(rf, nsim = 50, seed = 1))
```
