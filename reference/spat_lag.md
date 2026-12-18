# Spatially lagged variables

Computes the spatial lag \\Wx\\, i.e. the weighted average (for
row-standardised weights) of each observation's neighbours.

## Usage

``` r
spat_lag(x, w = NULL, var = NULL)
```

## Arguments

- x:

  A numeric vector, or an `sf`/data frame with `var`.

- w:

  A `spat_weights` object (default weights are built for `sf` input when
  `NULL`).

- var:

  Column name when `x` is a data frame.

## Value

A numeric vector of spatially lagged values.

## Examples

``` r
w <- spat_weights(spat_neighbors(nc_sids))
head(spat_lag(nc_sids, w, var = "SID74"))
#> [1] 1.666667 3.333333 3.200000 0.000000 8.750000 5.000000
```
