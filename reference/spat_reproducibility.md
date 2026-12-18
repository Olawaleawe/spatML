# Reproducibility record

Captures the information needed to reproduce an analysis: software
versions, platform, date, and for a `spat_ml` object its call, seed and
validation design.

## Usage

``` r
spat_reproducibility(object = NULL)
```

## Arguments

- object:

  Optional `spat_ml` object.

## Value

An object of class `spat_reproducibility` (a list).

## Examples

``` r
spat_reproducibility()
#> <spatML reproducibility record>
#>   Date      : 2026-12-18 17:02:10 UTC
#>   R         : R version 4.6.2 (2026-10-29)
#>   Platform  : x86_64-pc-linux-gnu
#>   Packages  : spatML 0.1.0, sf 1.1.4, ggplot2 4.0.5, ranger 0.18.0, xgboost 3.2.1.1, gbm 2.3.1, glmnet 5.2, e1071 1.7.17, nnet 7.3.21, mgcv 1.9.4, randomForest 4.7.1.2, rpart 4.1.27
```
