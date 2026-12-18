# Spatial machine learning: learners, spatial cross-validation and feature selection

[`spat_ml()`](https://olawaleawe.github.io/spatML/reference/spat_ml.md)
gives one interface to twelve learners for regression and binary
classification, always evaluated with spatially structured
cross-validation. This vignette covers the learners, spatial feature
engineering, validation designs, fair benchmarking, classification and
forward feature selection. The examples need the **ranger** package;
other learners are used when their packages are installed.

``` r

library(spatML)
soil <- meuse_soil[!is.na(meuse_soil$om), ]
spat_learners()[, c("learner", "package", "family", "classification", "installed")]
#>         learner      package                         family classification
#> 1        ranger       ranger                  Random forest           TRUE
#> 2  randomForest randomForest                  Random forest           TRUE
#> 3       xgboost      xgboost              Gradient boosting           TRUE
#> 4           gbm          gbm              Gradient boosting           TRUE
#> 5        glmnet       glmnet           Penalised regression           TRUE
#> 6           svm        e1071         Support vector machine           TRUE
#> 7          nnet         nnet                 Neural network           TRUE
#> 8           gam         mgcv     Generalised additive model           TRUE
#> 9         rpart        rpart Regression/classification tree           TRUE
#> 10          knn       (none)             Nearest neighbours           TRUE
#> 11           lm        stats                   Linear model          FALSE
#> 12          glm        stats       Generalised linear model           TRUE
#>    installed
#> 1       TRUE
#> 2       TRUE
#> 3       TRUE
#> 4       TRUE
#> 5       TRUE
#> 6       TRUE
#> 7       TRUE
#> 8       TRUE
#> 9       TRUE
#> 10      TRUE
#> 11      TRUE
#> 12      TRUE
```

## 1. Spatial feature engineering

Machine learning algorithms do not know that nearby observations are
related.
[`spat_features()`](https://olawaleawe.github.io/spatML/reference/spat_features.md)
adds coordinates, oblique (rotated) coordinates, spatial lags, distances
and local density.

``` r

soil <- spat_features(soil, rotations = c(30, 60), lag_vars = "elev")
names(soil)
#>  [1] "x"           "y"           "cadmium"     "copper"      "lead"       
#>  [6] "zinc"        "elev"        "dist"        "om"          "ffreq"      
#> [11] "soil"        "lime"        "landuse"     "dist_m"      "geometry"   
#> [16] "coord_x"     "coord_y"     "coord_rot30" "coord_rot60" "lag_elev"
```

## 2. Why spatial cross-validation?

Random cross-validation places neighbouring, autocorrelated observations
in both the training and the test set, so it rewards models for
interpolating between near-duplicates. Spatial designs hold out whole
areas (`"block"`, `"cluster"`), distinct parts of predictor space
(`"environmental"`), or exclude a buffer around each test set
(`buffer`).

``` r

folds <- spat_folds(soil, k = 5, method = "block", seed = 1)
plot(folds)
```

![](spatial-ml_files/figure-html/unnamed-chunk-3-1.png)

``` r

form <- log(zinc) ~ elev + dist + om + ffreq + soil
rf_random  <- spat_ml(form, soil, "ranger", validation = "random",
                      seed = 1, num.trees = 300)
rf_block   <- spat_ml(form, soil, "ranger", validation = "block",
                      seed = 1, num.trees = 300)
rf_cluster <- spat_ml(form, soil, "ranger", validation = "cluster",
                      buffer = 200, seed = 1, num.trees = 300)
rf_env     <- spat_ml(form, soil, "ranger", validation = "environmental",
                      seed = 1, num.trees = 300)
cmp <- spat_compare(`random` = rf_random, `block` = rf_block,
                    `cluster + 200 m buffer` = rf_cluster,
                    `environmental` = rf_env)
cmp
#> <spatML model comparison>
#>                   model algorithm    validation   RMSE    MAE     R2    bias
#>                  random    ranger        random 0.3339 0.2696 0.7844  0.0197
#>                   block    ranger         block 0.3628 0.2941 0.7455  0.0249
#>  cluster + 200 m buffer    ranger       cluster 0.3609 0.2964 0.7482  0.0307
#>           environmental    ranger environmental 0.4878 0.3978 0.5400 -0.0833
```

Random cross-validation gives the smallest error: it is the optimistic
estimate. The simulation study vignette quantifies this bias against a
known truth.

## 3. A fair benchmark of learners

Comparing learners is only fair when every learner sees exactly the same
spatial folds.

``` r

cl_folds <- spat_folds(soil, k = 5, method = "cluster", seed = 1)
learners <- intersect(c("ranger", "randomForest", "gbm", "glmnet", "svm",
                        "nnet", "knn", "rpart", "lm"),
                      spat_learners()$learner[spat_learners()$installed])
bench <- lapply(learners, function(a) spat_ml(form, soil, a, folds = cl_folds,
                                              seed = 1))
names(bench) <- learners
bm <- spat_compare(bench)
bm[order(bm$RMSE), ]
#> <spatML model comparison>
#>         model    algorithm validation   RMSE    MAE     R2    bias
#>        ranger       ranger    cluster 0.3536 0.2847 0.7583  0.0089
#>  randomForest randomForest    cluster 0.3615 0.2996 0.7473  0.0145
#>           gbm          gbm    cluster 0.3879 0.3047 0.7091  0.0037
#>           svm          svm    cluster 0.3994 0.3238 0.6915  0.0128
#>        glmnet       glmnet    cluster 0.4059 0.3412 0.6815  0.0088
#>          nnet         nnet    cluster 0.4112 0.3233 0.6731  0.0191
#>            lm           lm    cluster 0.4114 0.3425 0.6728  0.0249
#>           knn          knn    cluster 0.4186 0.3465 0.6612  0.0431
#>         rpart        rpart    cluster 0.5047 0.4060 0.5074 -0.0214
plot(bm)
```

![](spatial-ml_files/figure-html/unnamed-chunk-5-1.png)

A generalised additive model can include a smooth spatial trend
directly:

``` r

gam_xy <- spat_ml(log(zinc) ~ s(elev) + s(dist) + ffreq + s(x, y, k = 20),
                  soil, "gam", folds = cl_folds)
gam_xy$metrics[c("RMSE", "R2")]
#>      RMSE        R2 
#> 0.4910913 0.5337241
```

## 4. Binary classification

A factor response switches to classification: predictions are event
probabilities and metrics include AUC, Brier score and log loss. Here we
predict whether zinc exceeds the 500 ppm intervention level.

``` r

soil$high_zinc <- factor(soil$zinc > 500, labels = c("no", "yes"))
clf <- spat_ml(high_zinc ~ elev + dist + om + ffreq, soil, "ranger",
               folds = cl_folds, seed = 1, num.trees = 300)
clf
#> <spatML model>
#>   Formula     : high_zinc ~ elev + dist + om + ffreq
#>   Algorithm   : ranger
#>   Task        : classification (event = 'yes')
#>   Observations: 153
#>   Validation  : cluster, 5 folds
#>   Cross-validated performance:
#>     AUC         0.9757
#>     Brier       0.0617
#>     logloss     0.2019
#>     accuracy    0.9281
#>     sensitivity 0.9298
#>     specificity 0.9271
plot(clf)
```

![](spatial-ml_files/figure-html/unnamed-chunk-7-1.png)

``` r

table(predicted = predict(clf, type = "class"), observed = soil$high_zinc)
#>          observed
#> predicted no yes
#>       no  95   1
#>       yes  1  56
```

## 5. Forward feature selection

Variables such as coordinates often improve random cross-validation
while harming prediction in new areas.
[`spat_ffs()`](https://olawaleawe.github.io/spatML/reference/spat_ffs.md)
selects predictors by their contribution to *spatial* cross-validation
performance (Meyer et al. 2018).

``` r

sel <- spat_ffs(log(zinc) ~ elev + dist + om + ffreq + soil + coord_x + coord_y,
                soil, algorithm = "lm", folds = cl_folds)
sel
#> <spatML forward feature selection (spatial CV)>
#>   Selected : elev, om, dist
#>   Dropped  : ffreq, soil, coord_x, coord_y
#>   CV RMSE of selected model: 0.4012
#>   Models evaluated: 30
plot(sel)
```

![](spatial-ml_files/figure-html/unnamed-chunk-8-1.png)

## 6. Prediction maps

``` r

rf_map <- spat_ml(log(zinc) ~ dist + ffreq + soil, soil, "ranger",
                  validation = "block", seed = 1, num.trees = 300)
grid <- cbind(meuse_grid, predict(rf_map, meuse_grid, interval = "conformal"))
spat_map(grid, "fit", title = "Predicted log(zinc)", point_size = 0.6)
```

![](spatial-ml_files/figure-html/unnamed-chunk-9-1.png)

Explanation, fairness, uncertainty and applicability of such models are
covered in the explainable AI and responsible AI vignettes.
