# Local Moran's I (LISA) and spatial clusters

Computes Anselin's local Moran statistic for every observation with
analytical and conditional permutation inference, and classifies
significant observations as High-High, Low-Low, High-Low or Low-High
clusters and outliers.

## Usage

``` r
spat_local(
  x,
  w = NULL,
  var = NULL,
  nsim = 499,
  alpha = 0.05,
  p_adjust = "none",
  variance = c("total", "conditional"),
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

  Number of conditional permutations (0 for analytical inference only).

- alpha:

  Significance level for cluster classification.

- p_adjust:

  Multiple testing adjustment passed to
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) (e.g. `"fdr"`,
  `"bonferroni"`).

- variance:

  Analytical moments under `"total"` randomisation (Anselin 1995) or
  `"conditional"` randomisation (Sokal et al. 1998), which holds \\z_i\\
  fixed.

- seed:

  Optional random seed for the permutation test.

## Value

A data frame (or the input `sf` object with added columns) with `Ii`,
`E_Ii`, `Var_Ii`, `Z_Ii`, `p_value` (analytical, two-sided), `p_sim`
(folded permutation pseudo p-value), `quadrant` and `cluster`. The class
`spat_local` is added for plotting.

## References

Anselin, L. (1995). Local indicators of spatial association: LISA.
*Geographical Analysis*, 27, 93-115. Sokal, R. R., Oden, N. L. and
Thomson, B. A. (1998). Local spatial autocorrelation in a biological
model. *Geographical Analysis*, 30, 331-354.

## Examples

``` r
nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
lisa <- spat_local(nc_sids, var = "rate74", nsim = 199, seed = 42)
table(lisa$cluster)
#> 
#>       High-High         Low-Low        High-Low        Low-High Not significant 
#>               5               9               2               2              82 
plot(lisa)
```
