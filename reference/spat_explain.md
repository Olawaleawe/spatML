# Shapley value explanations for spatial models

Computes model-agnostic Shapley values for every observation and
predictor with the Monte Carlo permutation algorithm of Strumbelj and
Kononenko (2014). Each value is the contribution of a predictor to the
difference between that observation's prediction and the average
prediction. Because the explanations are attached to locations, they can
be mapped
([`spat_xai_map`](https://olawaleawe.github.io/spatML/reference/spat_xai_map.md))
and tested for spatial structure
([`summary()`](https://rdrr.io/r/base/summary.html)), revealing where
and how strongly each predictor drives the model.

## Usage

``` r
spat_explain(
  object,
  newdata = NULL,
  features = NULL,
  nsim = 50,
  background = "global",
  n_background = 200,
  k_local = 30,
  seed = NULL
)
```

## Arguments

- object:

  A `spat_ml` object.

- newdata:

  Observations to explain (an `sf` object keeps the locations for
  mapping). Defaults to the training data.

- features:

  Predictors to explain; defaults to all.

- nsim:

  Number of Monte Carlo samples per observation and feature. Larger
  values reduce Monte Carlo error.

- background:

  Reference distribution for the "absent feature" values: `"global"`
  (the training data, the classical choice), `"local"` (for each
  observation, its `k_local` nearest training locations), or a data
  frame of reference rows. With the local reference, each Shapley value
  answers a spatial question: why does the prediction here differ from
  predictions in the surrounding area?

- n_background:

  Maximum number of rows of a global background (sampled).

- k_local:

  Neighbourhood size for `background = "local"`.

- seed:

  Optional random seed.

## Value

An object of class `spat_explain` with elements `shap` (data frame of
Shapley values), `values` (feature values), `prediction`, `baseline`
(mean prediction over the reference distribution; one value per
observation for a local reference), `geometry`, `background` and `nsim`.
By construction `rowSums(shap) + baseline` approximates `prediction`.

## References

Strumbelj, E. and Kononenko, I. (2014). Explaining prediction models and
individual predictions with feature contributions. *Knowledge and
Information Systems*, 41, 647-665. Li, Z. (2022). Extracting spatial
effects from machine learning model using local interpretation method:
an example of SHAP and XGBoost. *Computers, Environment and Urban
Systems*, 96, 101845.

## Examples

``` r
m <- spat_ml(log(zinc) ~ elev + sqrt(dist) + ffreq, meuse_soil, "lm",
             validation = "none")
ex <- spat_explain(m, nsim = 20, seed = 1)
summary(ex)
#> <Shapley value importance and spatial structure of contributions>
#>  feature mean_abs      mean     sd moran_I   moran_p sig
#>     dist  0.38650 -0.006447 0.4589  0.6784 5.386e-57 ***
#>     elev  0.16900  0.003993 0.2088  0.4329 9.907e-25 ***
#>    ffreq  0.09746  0.002490 0.1006  0.4480 4.593e-26 ***
#> moran_I: spatial autocorrelation of each feature's contributions
spat_xai_map(ex, "dist")
```
