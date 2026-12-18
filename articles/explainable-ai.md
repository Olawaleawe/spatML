# Explainable spatial AI: where and why a model predicts what it does

Standard explainable AI asks *which* variables drive a model. For
spatial data the more useful question is *where* they drive it, and
whether their role changes across space. `spatML` attaches every
explanation to a location and provides four tools:

| Tool | Question answered |
|----|----|
| [`spat_importance()`](https://olawaleawe.github.io/spatML/reference/spat_importance.md) | How much does the model rely on each variable overall? |
| [`spat_explain()`](https://olawaleawe.github.io/spatML/reference/spat_explain.md) | How much does each variable contribute to each prediction (Shapley values), relative to the whole study area or to the local neighbourhood? |
| [`spat_lime()`](https://olawaleawe.github.io/spatML/reference/spat_lime.md) | What local linear model describes the predictor’s behaviour around each location? |
| [`spat_local_importance()`](https://olawaleawe.github.io/spatML/reference/spat_local_importance.md) | Which variable dominates the model in each part of the map? |

``` r

library(spatML)
soil <- meuse_soil[!is.na(meuse_soil$om), ]
rf <- spat_ml(log(zinc) ~ elev + dist + om + ffreq + soil, soil, "ranger",
              validation = "cluster", seed = 1, num.trees = 300)
```

## 1. Global importance

``` r

plot(spat_importance(rf, nsim = 5, seed = 1))
#> `height` was translated to `width`.
```

![](explainable-ai_files/figure-html/unnamed-chunk-2-1.png)

## 2. Shapley values with a global reference

Each prediction is decomposed into additive contributions that sum to
the difference between the prediction and the average prediction.

``` r

ex <- spat_explain(rf, nsim = 50, seed = 1)
ex
#> <spatML Shapley explanation>
#>   Observations : 153
#>   Features     : elev, dist, om, ffreq, soil
#>   Reference    : global
#>   Baseline     : 5.896 (mean prediction)
#>   MC samples   : 50 per observation and feature
#>   Additivity   : mean |sum(phi) + baseline - prediction| = 0.0539
#> Use summary() for importance and spatial structure of contributions.
plot(ex)
```

![](explainable-ai_files/figure-html/unnamed-chunk-3-1.png)

[`summary()`](https://rdrr.io/r/base/summary.html) adds Moran’s I of
each variable’s contributions. Significant spatial autocorrelation shows
that a variable’s effect forms regional patterns rather than being
constant.

``` r

summary(ex)
#> <Shapley value importance and spatial structure of contributions>
#>  feature mean_abs       mean      sd moran_I   moran_p sig
#>     dist  0.26540 -0.0023650 0.29820  0.6585 5.079e-53 ***
#>       om  0.17610 -0.0027920 0.19530  0.3275 8.077e-15 ***
#>     elev  0.15750  0.0012440 0.20250  0.4443 1.079e-25 ***
#>    ffreq  0.08154  0.0006757 0.08694  0.3956 1.359e-20 ***
#>     soil  0.03708 -0.0002651 0.04595  0.5649 3.496e-40 ***
#> moran_I: spatial autocorrelation of each feature's contributions
spat_xai_map(ex, c("dist", "elev"))
```

![](explainable-ai_files/figure-html/unnamed-chunk-4-1.png)

## 3. Shapley values with a spatially local reference

With `background = "local"`, absent features are filled in from the
nearest training locations. Each Shapley value then explains why the
prediction *at this location* differs from predictions in its own
neighbourhood: a spatial question that a global reference cannot answer.

``` r

exl <- spat_explain(rf, nsim = 50, background = "local", k_local = 25, seed = 1)
summary(exl)
#> <Shapley value importance and spatial structure of contributions>
#>  feature mean_abs       mean      sd moran_I   moran_p sig
#>     dist  0.18290  0.0220200 0.22290 0.49950 1.017e-31 ***
#>       om  0.14350  0.0207500 0.17140 0.15460 1.023e-04 ***
#>     elev  0.13220 -0.0012260 0.16790 0.13740 4.326e-04 ***
#>    ffreq  0.05657  0.0016060 0.07317 0.04609 1.122e-01    
#>     soil  0.02256 -0.0002093 0.03133 0.32850 4.708e-15 ***
#> moran_I: spatial autocorrelation of each feature's contributions
spat_xai_map(exl, c("dist", "elev"))
```

![](explainable-ai_files/figure-html/unnamed-chunk-5-1.png)

Comparing the two summaries separates variables that matter because they
differ *between* regions (large global, small local contributions) from
variables that matter *within* neighbourhoods.

``` r

cmp <- merge(summary(ex)[, c("feature", "mean_abs")],
             summary(exl)[, c("feature", "mean_abs")],
             by = "feature", suffixes = c("_global", "_local"))
cmp$local_share <- round(cmp$mean_abs_local / cmp$mean_abs_global, 2)
cmp
#>   feature mean_abs_global mean_abs_local local_share
#> 1    dist      0.26535643     0.18285477        0.69
#> 2    elev      0.15751749     0.13221328        0.84
#> 3   ffreq      0.08153628     0.05656831        0.69
#> 4      om      0.17610023     0.14352838        0.82
#> 5    soil      0.03708442     0.02256490        0.61
```

## 4. Spatial LIME

[`spat_lime()`](https://olawaleawe.github.io/spatML/reference/spat_lime.md)
fits a weighted linear surrogate of the model around each observation.
With `k_local`, perturbations are drawn from the geographic
neighbourhood, so the surrogate describes the model’s behaviour locally
in both feature space and geographic space. Coefficients are changes in
the prediction per standard deviation of each numeric variable.

``` r

sl <- spat_lime(rf, n_samples = 200, k_local = 40, seed = 1)
sl
#> <spatML local surrogate (LIME) explanation>
#>   Observations : 153
#>   Features     : elev, dist, om, ffreq, soil
#>   Perturbations: 200 per observation, reference local (40 nearest locations)
#>   Fidelity     : median weighted R2 of surrogates = 0.816
#> Coefficients: change in prediction per SD (numeric) or for the observed level (factor).
spat_xai_map(sl, c("dist", "om"))
```

![](explainable-ai_files/figure-html/unnamed-chunk-7-1.png)

The fidelity (weighted R-squared) of each surrogate tells where a linear
summary of the model is trustworthy.

``` r

summary(sl$fidelity)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.5212  0.7643  0.8156  0.8005  0.8559  0.9071
```

## 5. Geographically varying importance

[`spat_local_importance()`](https://olawaleawe.github.io/spatML/reference/spat_local_importance.md)
smooths absolute contributions with a geographically weighted kernel and
reports the locally dominant variable.

``` r

li <- spat_local_importance(ex, k = 30)
table(li$dominant)
#> 
#>  elev  dist    om ffreq  soil 
#>    19   134     0     0     0
plot(li)
```

![](explainable-ai_files/figure-html/unnamed-chunk-9-1.png)

``` r

plot(li, feature = "elev")
```

![](explainable-ai_files/figure-html/unnamed-chunk-9-2.png)

Distance to the river dominates almost everywhere, but elevation takes
over in parts of the floodplain where distance varies little: an insight
that a single global importance ranking hides.
