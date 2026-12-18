# Area of applicability of a spatial prediction model

Computes the dissimilarity index (DI) of new locations to the training
data in predictor space and delineates the area of applicability (AOA):
the region where the model can be expected to perform as well as in
cross-validation (Meyer and Pebesma 2021). Predictions outside the AOA
are extrapolations and should be reported with caution.

## Usage

``` r
spat_aoa(object, newdata, weights = NULL)
```

## Arguments

- object:

  A `spat_ml` object.

- newdata:

  Prediction locations with the predictors.

- weights:

  Variable weights: `NULL` (equal), `"importance"` (permutation
  importance from
  [`spat_importance`](https://olawaleawe.github.io/spatML/reference/spat_importance.md))
  or a named numeric vector by predictor.

## Value

An object of class `spat_aoa`: `newdata` (as given) with columns `DI`
and `AOA`, plus the threshold, the training DI values and the share of
new locations inside the AOA.

## Details

Predictors are expanded to a numeric design (factors as indicators),
standardised with training means and standard deviations and weighted.
The DI of a location is its distance to the nearest training point
divided by the mean distance between training points. Training DI values
are computed against training points in other cross-validation folds,
and the threshold is their outlier-removed maximum (the upper whisker
\\Q_3 + 1.5\\IQR\\, capped at the maximum).

## References

Meyer, H. and Pebesma, E. (2021). Predicting into unknown space?
Estimating the area of applicability of spatial prediction models.
*Methods in Ecology and Evolution*, 12, 1620-1633.

## Examples

``` r
m <- spat_ml(log(zinc) ~ dist + ffreq + soil, meuse_soil, "lm",
             validation = "cluster", seed = 1)
aoa <- spat_aoa(m, meuse_grid)
aoa
#> <spatML area of applicability>
#>   Prediction locations : 3103
#>   DI threshold         : 0.2814
#>   Inside the AOA       : 96.2%
#>   DI range (new data)  : 0.000 to 0.768
plot(aoa)
```
