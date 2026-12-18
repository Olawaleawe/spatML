# Regular prediction grid

Creates a regular grid of points covering an `sf` object, clipped to its
convex hull (points) or union (polygons).

## Usage

``` r
spat_grid(x, cellsize = NULL, clip = TRUE)
```

## Arguments

- x:

  An `sf` object.

- cellsize:

  Grid spacing in CRS units. Defaults to 1/50 of the longer side of the
  bounding box.

- clip:

  Logical; clip the grid to the study area.

## Value

An `sf` object of grid points with columns `x` and `y`.

## Examples

``` r
g <- spat_grid(meuse_soil, cellsize = 100)
nrow(g)
#> [1] 544
```
