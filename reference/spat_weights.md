# Spatial weights

Converts a neighbourhood structure into a spatial weights object.

## Usage

``` r
spat_weights(nb, style = c("W", "B", "C"), ...)
```

## Arguments

- nb:

  A `spat_nb` object, or an `sf` object (in which case neighbours are
  built with `spat_neighbors(nb, ...)`).

- style:

  Weighting style: `"W"` row standardised (rows sum to one), `"B"`
  binary, or `"C"` globally standardised (all weights sum to n).

- ...:

  Passed to
  [`spat_neighbors`](https://olawaleawe.github.io/spatML/reference/spat_neighbors.md)
  when `nb` is an `sf` object.

## Value

An object of class `spat_weights`: a list with elements `neighbours`,
`weights`, `style` and `n`.

## Examples

``` r
w <- spat_weights(spat_neighbors(nc_sids))
w
#> <spatML spatial weights>
#>   Neighbour type  : queen
#>   Style           : W
#>   Observations    : 100
#>   Non-zero links  : 490 (4.90% of n^2)
#>   Sum of weights  : 100.00
w2 <- spat_weights(meuse_soil, type = "knn", k = 6)
```
