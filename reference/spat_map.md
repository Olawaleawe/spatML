# Publication-quality maps of spatial data

Draws a choropleth map for polygons or a proportional colour map for
points using ggplot2. The returned object can be further customised with
standard ggplot2 syntax.

## Usage

``` r
spat_map(
  x,
  var = NULL,
  title = NULL,
  palette = "viridis",
  midpoint = 0,
  point_size = 2,
  legend = var
)
```

## Arguments

- x:

  An `sf` object.

- var:

  Name of the variable to map. If `NULL` only geometries are drawn.

- title:

  Optional plot title.

- palette:

  Viridis palette option (`"viridis"`, `"magma"`, `"plasma"`,
  `"inferno"`, `"cividis"`, ...) or `"diverging"` for a blue-white-red
  scale centred at `midpoint`.

- midpoint:

  Centre of the diverging scale.

- point_size:

  Point size for point data.

- legend:

  Legend title; defaults to `var`.

## Value

A `ggplot` object.

## Examples

``` r
spat_map(nc_sids, "SID74", title = "SIDS cases, 1974-78")

spat_map(meuse_soil, "zinc", palette = "magma")
```
