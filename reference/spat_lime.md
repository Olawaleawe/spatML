# Spatial local surrogate explanations (spatial LIME)

Explains each prediction with a local, interpretable linear surrogate of
the model in the spirit of LIME (Ribeiro et al. 2016). Perturbed inputs
are drawn feature by feature from a reference distribution, weighted by
their similarity to the observation being explained, and a weighted
linear model of the predictions on the standardised feature differences
is fitted. In the spatial variant (`k_local` given) the reference
distribution is the set of training observations nearest in geographic
space, so perturbations stay realistic for that place and the surrogate
describes the model's behaviour locally both in feature space and in
geographic space.

## Usage

``` r
spat_lime(
  object,
  newdata = NULL,
  n_samples = 300,
  k_local = NULL,
  kernel_width = NULL,
  seed = NULL
)
```

## Arguments

- object:

  A `spat_ml` object.

- newdata:

  Observations to explain (defaults to the training data).

- n_samples:

  Number of perturbations per observation.

- k_local:

  If given, perturbations are drawn from the `k_local` nearest training
  locations (spatial LIME); if `NULL`, from all training data (standard
  LIME).

- kernel_width:

  Width of the exponential similarity kernel on the standardised feature
  distance; defaults to \\0.75\sqrt{p}\\.

- seed:

  Optional random seed.

## Value

An object of class `c("spat_lime", "spat_explain")`: the `shap` element
holds the local surrogate coefficients (change in prediction per
standard deviation of a numeric feature, or for taking the observed
level of a factor), so
[`summary()`](https://rdrr.io/r/base/summary.html),
[`spat_xai_map`](https://olawaleawe.github.io/spatML/reference/spat_xai_map.md)
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) work as for
Shapley values. `fidelity` is the weighted R-squared of each surrogate.

## References

Ribeiro, M. T., Singh, S. and Guestrin, C. (2016). "Why should I trust
you?" Explaining the predictions of any classifier. *Proceedings of the
22nd ACM SIGKDD Conference*, 1135-1144.

## Examples

``` r
m <- spat_ml(log(zinc) ~ elev + dist + ffreq, meuse_soil, "lm",
             validation = "none")
sl <- spat_lime(m, n_samples = 100, k_local = 40, seed = 1)
summary(sl)
#> <Local effect importance and spatial structure of contributions>
#>  feature mean_abs     mean       sd  moran_I   moran_p sig
#>     dist   0.3770 -0.37700 0.008003 -0.05277 8.638e-01    
#>     elev   0.2200 -0.22000 0.007793 -0.07257 9.401e-01    
#>    ffreq   0.1987  0.06074 0.198400  0.35990 1.364e-17 ***
#> moran_I: spatial autocorrelation of each feature's contributions
spat_xai_map(sl, "dist")
```
