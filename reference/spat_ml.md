# Spatial machine learning with spatial cross-validation

Fits a predictive model and estimates its performance with spatially
structured cross-validation in one call, through a common interface to
twelve learners (see
[`spat_learners`](https://olawaleawe.github.io/spatML/reference/spat_learners.md))
or any user-defined learner. Regression and binary classification are
supported.

## Usage

``` r
spat_ml(
  formula,
  data,
  algorithm = "ranger",
  validation = c("block", "cluster", "environmental", "random", "buffer_loo", "none"),
  k = 5,
  folds = NULL,
  buffer = 0,
  block_size = NULL,
  positive = NULL,
  seed = NULL,
  ...
)
```

## Arguments

- formula:

  Model formula, e.g. `log(zinc) ~ elev + dist + om`. A numeric response
  gives regression; a factor, character or logical response with two
  classes gives binary classification.

- data:

  An `sf` object (required for spatial validation) or a data frame (with
  user-supplied `folds`).

- algorithm:

  One of the learners listed by
  [`spat_learners()`](https://olawaleawe.github.io/spatML/reference/spat_learners.md):
  `"ranger"` (alias `"rf"`), `"randomForest"`, `"xgboost"`, `"gbm"`
  (alias `"boosting"`), `"glmnet"`, `"svm"`, `"nnet"`, `"gam"`,
  `"rpart"`, `"knn"`, `"lm"`, `"glm"`; or a custom learner: a list with
  `fit = function(formula, data, ...)` and
  `predict = function(object, newdata)` returning numeric predictions
  (probabilities of the positive class for classification), and
  optionally `label`.

- validation:

  `"block"`, `"cluster"`, `"environmental"`, `"random"`, `"buffer_loo"`
  (leave one observation out, excluding training observations within
  `buffer`) or `"none"`.

- k:

  Number of folds.

- folds:

  Optional precomputed fold vector (e.g. from
  [`spat_folds`](https://olawaleawe.github.io/spatML/reference/spat_folds.md));
  overrides `validation`.

- buffer:

  Distance; training observations closer than this to any test
  observation are excluded in each fold (spatial buffering).

- block_size:

  Block size for `validation = "block"`.

- positive:

  For classification, the class treated as the event (default: the
  second factor level).

- seed:

  Optional random seed for folds and learners.

- ...:

  Further arguments passed to the learner (e.g. `num.trees` for ranger,
  `nrounds` and `eta` for xgboost, `alpha` for glmnet, `size` for nnet,
  `k` for `"knn"`).

## Value

An object of class `spat_ml` containing the final model fitted to all
data (`model`), cross-validated predictions (`cv`), overall and per-fold
metrics, the folds, the task and the data.

## See also

[`spat_learners`](https://olawaleawe.github.io/spatML/reference/spat_learners.md),
[`spat_evaluate`](https://olawaleawe.github.io/spatML/reference/spat_evaluate.md),
[`spat_compare`](https://olawaleawe.github.io/spatML/reference/spat_compare.md),
[`spat_explain`](https://olawaleawe.github.io/spatML/reference/spat_explain.md),
[`spat_audit`](https://olawaleawe.github.io/spatML/reference/spat_audit.md)

## Examples

``` r
m_lm <- spat_ml(log(zinc) ~ elev + sqrt(dist) + ffreq, meuse_soil,
                algorithm = "lm", validation = "block", seed = 1)
m_lm
#> <spatML model>
#>   Formula     : log(zinc) ~ elev + sqrt(dist) + ffreq
#>   Algorithm   : lm
#>   Task        : regression
#>   Observations: 155
#>   Validation  : block, 5 folds
#>   Cross-validated performance:
#>     RMSE        0.4093
#>     MAE         0.3311
#>     R2          0.6765
#>     bias        0.0077
#>     r           0.8234
#>     CCC         0.8143

# Binary classification: is zinc above the 500 ppm intervention level?
meuse_soil$high_zinc <- factor(meuse_soil$zinc > 500, labels = c("no", "yes"))
m_cls <- spat_ml(high_zinc ~ elev + dist + ffreq, meuse_soil, "glm",
                 validation = "cluster", seed = 1)
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
m_cls$metrics
#>         AUC       Brier     logloss    accuracy sensitivity specificity 
#>   0.9219477   0.1008895   0.5945940   0.8645161   0.7894737   0.9081633 
# \donttest{
if (requireNamespace("ranger", quietly = TRUE)) {
  m_rf <- spat_ml(log(zinc) ~ elev + dist + om + ffreq + soil,
                  meuse_soil[!is.na(meuse_soil$om), ],
                  algorithm = "ranger", validation = "cluster", k = 5,
                  seed = 1, num.trees = 300)
  plot(m_rf)
}

# }
```
