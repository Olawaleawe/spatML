# Disease mapping: standardised morbidity ratios and smoothed risks

Computes expected counts by indirect standardisation, standardised
morbidity (or mortality) ratios with exact Poisson confidence intervals,
and empirical Bayes smoothed relative risks that stabilise estimates for
areas with small populations.

## Usage

``` r
spat_disease(
  x,
  observed,
  expected = NULL,
  population = NULL,
  smooth = c("global", "local", "none"),
  w = NULL,
  conf_level = 0.95
)
```

## Arguments

- x:

  An `sf` object (or data frame) of areas.

- observed:

  Name of the column of observed counts.

- expected:

  Name of a column of expected counts. If `NULL`, expected counts are
  computed from `population` using the overall rate.

- population:

  Name of the column holding the population at risk.

- smooth:

  Smoothing method: `"global"` (shrinkage towards the overall mean),
  `"local"` (shrinkage towards the neighbourhood mean, requires `w`), or
  `"none"`.

- w:

  A `spat_weights` object for local smoothing. Built automatically for
  `sf` input when `NULL`.

- conf_level:

  Confidence level for the exact Poisson interval.

## Value

The input with added columns `observed`, `expected`, `smr`, `smr_lower`,
`smr_upper`, `p_value` (two-sided exact Poisson test of SMR = 1),
`eb_rr` (smoothed relative risk) and `shrinkage` (weight given to the
raw SMR). The class `spat_disease` is added.

## References

Marshall, R. J. (1991). Mapping disease and mortality rates using
empirical Bayes estimators. *Journal of the Royal Statistical Society
C*, 40, 283-294. [doi:10.2307/2347593](https://doi.org/10.2307/2347593)

## Examples

``` r
dm <- spat_disease(nc_sids, observed = "SID74", population = "BIR74")
summary(dm$smr)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.5362  0.9179  1.0119  1.2881  4.7264 
summary(dm$eb_rr)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.5229  0.8316  0.9705  1.0233  1.1574  2.3937 
plot(dm)
```
