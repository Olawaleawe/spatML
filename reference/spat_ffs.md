# Forward feature selection with spatial cross-validation

Selects predictors by their contribution to spatially cross-validated
performance (Meyer et al. 2018): all pairs of candidate predictors are
evaluated first, then the remaining predictors are added one at a time
as long as the spatial cross-validation loss improves. Predictors that
only help a model interpolate between nearby training locations, such as
coordinates, tend to be dropped.

## Usage

``` r
spat_ffs(
  formula,
  data,
  algorithm = "lm",
  folds = NULL,
  k = 5,
  metric = NULL,
  seed = NULL,
  ...
)
```

## Arguments

- formula:

  Formula with the response and all candidate predictors.

- data:

  An `sf` object.

- algorithm:

  Learner (see
  [`spat_learners`](https://olawaleawe.github.io/spatML/reference/spat_learners.md)).

- folds:

  Fold vector; by default spatial cluster folds.

- k:

  Number of folds when `folds` is `NULL`.

- metric:

  Loss to minimise; defaults to RMSE (regression) or Brier score
  (classification).

- seed:

  Optional random seed.

- ...:

  Passed to the learner.

## Value

An object of class `spat_ffs` with the `selected` variables, the
selection `history` and the final `model`.

## References

Meyer, H., Reudenbach, C., Hengl, T., Katurji, M. and Nauss, T. (2018).
Improving performance of spatio-temporal machine learning models using
forward feature selection and target-oriented validation. *Environmental
Modelling and Software*, 101, 1-9.

## Examples

``` r
sel <- spat_ffs(log(zinc) ~ elev + dist + ffreq + soil + x + y,
                meuse_soil, algorithm = "lm", k = 5, seed = 1)
sel
#> <spatML forward feature selection (spatial CV)>
#>   Selected : elev, dist
#>   Dropped  : ffreq, soil, x, y
#>   CV RMSE of selected model: 0.4557
#>   Models evaluated: 19
```
