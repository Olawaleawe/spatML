# Moran scatterplot

Plots standardised values against their spatial lag. The slope of the
regression line equals Moran's I for row-standardised weights.

## Usage

``` r
spat_moran_plot(x, w = NULL, var = NULL)
```

## Arguments

- x:

  A numeric vector, or an `sf` object with `var`.

- w:

  A `spat_weights` object. Built automatically for `sf` input when
  `NULL`.

- var:

  Column name when `x` is an `sf` object.

## Value

A `ggplot` object.

## Examples

``` r
nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
spat_moran_plot(nc_sids, var = "rate74")
```
