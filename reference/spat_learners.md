# Available machine learning algorithms

Lists the learners that
[`spat_ml`](https://olawaleawe.github.io/spatML/reference/spat_ml.md)
can fit, the package that provides each one, the tasks it supports, its
main tuning arguments (passed through `...` of
[`spat_ml()`](https://olawaleawe.github.io/spatML/reference/spat_ml.md))
and whether that package is installed.

## Usage

``` r
spat_learners()
```

## Value

A data frame with one row per learner.

## Examples

``` r
spat_learners()
#>         learner      package                         family regression
#> 1        ranger       ranger                  Random forest       TRUE
#> 2  randomForest randomForest                  Random forest       TRUE
#> 3       xgboost      xgboost              Gradient boosting       TRUE
#> 4           gbm          gbm              Gradient boosting       TRUE
#> 5        glmnet       glmnet           Penalised regression       TRUE
#> 6           svm        e1071         Support vector machine       TRUE
#> 7          nnet         nnet                 Neural network       TRUE
#> 8           gam         mgcv     Generalised additive model       TRUE
#> 9         rpart        rpart Regression/classification tree       TRUE
#> 10          knn       (none)             Nearest neighbours       TRUE
#> 11           lm        stats                   Linear model       TRUE
#> 12          glm        stats       Generalised linear model       TRUE
#>    classification                                         key_arguments
#> 1            TRUE              num.trees, mtry, min.node.size, quantreg
#> 2            TRUE                                 ntree, mtry, nodesize
#> 3            TRUE  nrounds, eta, max_depth, subsample, colsample_bytree
#> 4            TRUE n.trees, interaction.depth, shrinkage, n.minobsinnode
#> 5            TRUE                    alpha (0 ridge to 1 lasso), nfolds
#> 6            TRUE                          kernel, cost, gamma, epsilon
#> 7            TRUE                      size, decay (default 0.3), maxit
#> 8            TRUE                 formula terms such as s(x, y); method
#> 9            TRUE                                cp, minsplit, maxdepth
#> 10           TRUE                                                     k
#> 11          FALSE                                                (none)
#> 12           TRUE                                                family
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
