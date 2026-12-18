# Getis-Ord Gi and Gi\* hot spot statistics

Computes the Getis-Ord local G statistic as a standard normal z-score
and classifies hot and cold spots at the 90, 95 and 99 percent levels.

## Usage

``` r
spat_getis(x, w = NULL, var = NULL, star = TRUE, p_adjust = "none")
```

## Arguments

- x:

  A numeric vector, or an `sf` object with `var`.

- w:

  A `spat_weights` object. Built automatically for `sf` input when
  `NULL`.

- var:

  Column name when `x` is an `sf` object.

- star:

  Logical; if `TRUE` (default) compute Gi\*, which includes each
  observation in its own neighbourhood.

- p_adjust:

  Multiple testing adjustment passed to
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html).

## Value

A data frame (or the input `sf` object with added columns) with `Gi_z`,
`p_value` and `hotspot`, of class `spat_getis`.

## References

Ord, J. K. and Getis, A. (1995). Local spatial autocorrelation
statistics: distributional issues and an application. *Geographical
Analysis*, 27, 286-306.

## Examples

``` r
hs <- spat_getis(meuse_soil, var = "zinc")
table(hs$hotspot)
#> 
#>  Hot spot (99%)  Hot spot (95%)  Hot spot (90%) Not significant Cold spot (90%) 
#>              18               3               4              98              14 
#> Cold spot (95%) Cold spot (99%) 
#>              18               0 
plot(hs)
```
