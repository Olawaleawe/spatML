# Global Moran's I test for spatial autocorrelation

Computes Moran's I with its analytical expectation and variance (under
the randomisation or normality assumption) and, optionally, a Monte
Carlo permutation test.

## Usage

``` r
spat_moran(
  x,
  w = NULL,
  var = NULL,
  nsim = 999,
  alternative = c("greater", "less", "two.sided"),
  assumption = c("randomisation", "normality"),
  seed = NULL
)
```

## Arguments

- x:

  A numeric vector, or an `sf` object with `var`.

- w:

  A `spat_weights` object. Built automatically for `sf` input when
  `NULL`.

- var:

  Column name when `x` is an `sf` object.

- nsim:

  Number of random permutations for the Monte Carlo test (0 to skip).

- alternative:

  `"greater"` (positive autocorrelation), `"less"` or `"two.sided"`.

- assumption:

  `"randomisation"` or `"normality"` for the analytical variance.

- seed:

  Optional random seed for the permutation test.

## Value

An object of class `spat_moran` with elements `I`, `expected`,
`variance`, `z`, `p_value`, `p_sim` (permutation p-value), `sim`
(permuted statistics) and `n`.

## References

Moran, P. A. P. (1950). Notes on continuous stochastic phenomena.
*Biometrika*, 37, 17-23. Cliff, A. D. and Ord, J. K. (1981). *Spatial
Processes*. Pion, London.

## Examples

``` r
nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
mt <- spat_moran(nc_sids, var = "rate74", nsim = 199, seed = 1)
mt
#> <Global Moran's I>
#>   Variable      : rate74 (n = 100)
#>   Moran's I     : 0.2309   E[I] = -0.0101   Var[I] = 0.004065
#>   z (randomisation) = 3.780, p = 7.839e-05 (greater)
#>   Permutation test: p = 0.005 (199 simulations)
plot(mt)
```
