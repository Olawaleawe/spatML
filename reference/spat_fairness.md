# Geographic fairness audit of predictive performance

Evaluates whether a model performs equally well across regions or
population subgroups, using its cross-validated predictions. Large
disparities in error or systematic regional bias mean that decisions
based on the model would be less reliable for some places than others.

## Usage

``` r
spat_fairness(object, group, group_col = NULL, min_n = 5)
```

## Arguments

- object:

  A `spat_ml` object.

- group:

  The grouping: the name of a column in the model data, a vector with
  one value per observation, or an `sf` polygon layer of regions (joined
  spatially to the observations).

- group_col:

  When `group` is a polygon layer, the column of region labels.

- min_n:

  Groups with fewer observations are reported but excluded from the
  disparity summary.

## Value

An object of class `spat_fairness` with a per-group table (regression:
`n`, `RMSE`, `MAE`, `bias`, `R2`; classification: `n`, `AUC`, `Brier`,
`accuracy`, `sensitivity`, `specificity`, `bias`), disparity measures
(ratio and gap of the main loss, bias range) and Kruskal-Wallis tests of
differences in signed and absolute errors between groups.

## Examples

``` r
m <- spat_ml(log(zinc) ~ elev + sqrt(dist), meuse_soil, "lm",
             validation = "block", seed = 1)
fa <- spat_fairness(m, group = "soil")
fa
#> <spatML geographic fairness audit>
#>  group  n   RMSE    MAE    bias      R2
#>      1 97 0.4113 0.3165 -0.0162  0.6388
#>      2 46 0.3432 0.2731  0.0111  0.3844
#>      3 12 0.3718 0.2987 -0.0307 -0.1263
#> 
#>   Overall RMSE      : 0.3892
#>   RMSE ratio (max/min): 1.198   RMSE gap: 0.0681
#>   Bias range        : 0.0418
#>   Kruskal-Wallis, signed errors  : p = 0.705
#>   Kruskal-Wallis, absolute errors: p = 0.876
plot(fa)
```
