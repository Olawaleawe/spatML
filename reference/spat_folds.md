# Spatial cross-validation folds

Partitions observations into folds that respect spatial structure.
Random splits leave nearby, autocorrelated observations on both sides of
the split and so overstate predictive performance; spatial blocking
evaluates the model on areas it has not seen.

## Usage

``` r
spat_folds(
  x,
  k = 5,
  method = c("block", "cluster", "environmental", "random"),
  block_size = NULL,
  covariates = NULL,
  seed = NULL
)
```

## Arguments

- x:

  An `sf` object or a two-column coordinate matrix.

- k:

  Number of folds.

- method:

  `"block"` (square spatial blocks assigned to folds), `"cluster"`
  (k-means clusters of coordinates, i.e. leave one spatial cluster out),
  `"environmental"` (k-means clusters of the standardised `covariates`,
  so that each fold represents a distinct part of predictor space) or
  `"random"`.

- block_size:

  Side length of square blocks for `"block"`, in CRS units. Defaults to
  a size that gives about `4k` blocks over the bounding box. A useful
  choice is the range of spatial autocorrelation of the residuals (see
  [`spat_varfit`](https://olawaleawe.github.io/spatML/reference/spat_varfit.md)).

- covariates:

  For `method = "environmental"`: a data frame (or character vector of
  column names in `x`) of predictors. Factors are expanded to indicator
  columns.

- seed:

  Optional random seed.

## Value

An integer vector of fold labels with class `spat_folds`.

## References

Roberts, D. R. et al. (2017). Cross-validation strategies for data with
temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*,
40, 913-929.

## Examples

``` r
f <- spat_folds(meuse_soil, k = 5, method = "block", seed = 1)
table(f)
#> f
#>  1  2  3  4  5 
#> 36 29 30 34 26 
plot(f)

fe <- spat_folds(meuse_soil, k = 4, method = "environmental",
                 covariates = c("elev", "dist", "soil"), seed = 1)
table(fe)
#> fe
#>  1  2  3  4 
#> 51 12 45 47 
```
