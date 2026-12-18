# Compare models and validation strategies

Tabulates cross-validated metrics of several `spat_ml` fits side by
side. Comparing random and spatial validation of the same model reveals
how optimistic random cross-validation is under spatial autocorrelation;
comparing learners under the same spatial folds gives a fair benchmark.

## Usage

``` r
spat_compare(..., metrics = NULL)
```

## Arguments

- ...:

  `spat_ml` objects, optionally named, or a single list of them.

- metrics:

  Metrics to report (see
  [`spat_evaluate`](https://olawaleawe.github.io/spatML/reference/spat_evaluate.md));
  defaults depend on the task.

## Value

A data frame of class `spat_compare`.

## Examples

``` r
f <- log(zinc) ~ elev + sqrt(dist)
cmp <- spat_compare(
  random = spat_ml(f, meuse_soil, "lm", validation = "random", seed = 1),
  block  = spat_ml(f, meuse_soil, "lm", validation = "block", seed = 1))
cmp
#> <spatML model comparison>
#>   model algorithm validation   RMSE    MAE     R2    bias
#>  random        lm     random 0.3894 0.3052 0.7072 -0.0016
#>   block        lm      block 0.3892 0.3022 0.7074 -0.0092
```
