# Empirical Bayes smoothing of relative risks

Shrinks raw standardised ratios \\O_i/E_i\\ towards a global or local
mean using the method-of-moments estimator of Marshall (1991). Areas
with small expected counts are shrunk most.

## Usage

``` r
spat_smooth(observed, expected, w = NULL, method = c("global", "local"))
```

## Arguments

- observed:

  Numeric vector of observed counts.

- expected:

  Numeric vector of expected counts (or populations at risk, in which
  case the result is a smoothed rate).

- w:

  A `spat_weights` object, required for `method = "local"`.

- method:

  `"global"` or `"local"`.

## Value

A list with `rr` (smoothed relative risk), `raw` (raw ratio),
`shrinkage` (weight on the raw ratio, between 0 and 1), `prior_mean` and
`prior_var`.

## Examples

``` r
eb <- spat_smooth(nc_sids$SID74, nc_sids$BIR74 * sum(nc_sids$SID74) /
                  sum(nc_sids$BIR74))
range(eb$raw); range(eb$rr)
#> [1] 0.000000 4.726392
#> [1] 0.5229047 2.3937353
```
