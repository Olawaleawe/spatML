# Geographically varying feature importance

Smooths the absolute contributions of an explanation over space with a
geographically weighted (bisquare, adaptive) kernel, giving each
location an importance score per feature and its locally dominant
feature. This turns a global importance ranking into a map of where each
predictor drives the model.

## Usage

``` r
spat_local_importance(explanation, k = 30)
```

## Arguments

- explanation:

  A `spat_explain` (or `spat_lime`) object computed on `sf` data.

- k:

  Number of nearest locations in each kernel.

## Value

An `sf` object of class `spat_local_importance` with one column
`imp_<feature>` per feature, the share of local importance of each
(`share_<feature>`) and the `dominant` feature.

## Examples

``` r
m <- spat_ml(log(zinc) ~ elev + dist + ffreq, meuse_soil, "lm",
             validation = "none")
li <- spat_local_importance(spat_explain(m, nsim = 20, seed = 1), k = 30)
table(li$dominant)
#> 
#>  elev  dist ffreq 
#>    19   136     0 
plot(li)
```
