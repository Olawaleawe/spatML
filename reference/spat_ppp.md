# Construct a point pattern

Creates a planar point pattern in a rectangular observation window.

## Usage

``` r
spat_ppp(x, coords = c("x", "y"), window = NULL)
```

## Arguments

- x:

  An `sf` object of points, a data frame, or a two-column matrix of
  coordinates.

- coords:

  For data frames, the names of the coordinate columns.

- window:

  Numeric vector `c(xmin, xmax, ymin, ymax)` giving the rectangular
  observation window. Defaults to the bounding box of the points.

## Value

An object of class `spat_ppp` with elements `x`, `y`, `window`, `n`,
`area` and `intensity`.

## Examples

``` r
pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
pp
#> <spatML point pattern>
#>   Points    : 62
#>   Window    : [0, 1] x [0, 1]
#>   Area      : 1
#>   Intensity : 62 points per unit area
plot(pp)
```
