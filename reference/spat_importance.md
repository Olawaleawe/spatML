# Permutation variable importance

Model-agnostic importance: the increase in prediction error when the
values of one predictor are randomly permuted, averaged over `nsim`
permutations.

## Usage

``` r
spat_importance(object, data = NULL, nsim = 10, metric = NULL, seed = NULL)
```

## Arguments

- object:

  A `spat_ml` object.

- data:

  Data on which importance is computed; defaults to the training data.
  Supplying held-out data gives an out-of-sample measure.

- nsim:

  Number of permutations per variable.

- metric:

  Loss metric; defaults to `"RMSE"` for regression and `"Brier"` for
  classification (any loss accepted by
  [`spat_evaluate`](https://olawaleawe.github.io/spatML/reference/spat_evaluate.md),
  such as `"MAE"` or `"logloss"`).

- seed:

  Optional random seed.

## Value

A data frame of class `spat_importance` with columns `variable`,
`importance` (mean increase in the metric) and `sd`, sorted by
importance.

## Examples

``` r
m <- spat_ml(log(zinc) ~ elev + sqrt(dist) + ffreq, meuse_soil, "lm",
             validation = "none")
imp <- spat_importance(m, nsim = 5, seed = 1)
imp
#>   variable importance          sd
#> 1     dist 0.33990196 0.037875641
#> 2     elev 0.09915183 0.020018177
#> 3    ffreq 0.02134538 0.007046241
plot(imp)
#> `height` was translated to `width`.
```
