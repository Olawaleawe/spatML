# Import and prepare spatial data

A single entry point that turns a file, a data frame with coordinate
columns or an existing `sf` object into an `sf` object ready for
analysis with spatML.

## Usage

``` r
spat_data(
  x,
  coords = NULL,
  crs = NULL,
  transform = NULL,
  make_valid = FALSE,
  ...
)
```

## Arguments

- x:

  A path to a spatial file readable by
  [`st_read`](https://r-spatial.github.io/sf/reference/st_read.html)
  (shapefile, GeoPackage, GeoJSON, ...), a data frame, or an `sf`
  object.

- coords:

  For data frames, a character vector of length two giving the names of
  the x (longitude) and y (latitude) columns.

- crs:

  Coordinate reference system assigned when the input has none (an EPSG
  code or any value accepted by
  [`st_crs`](https://r-spatial.github.io/sf/reference/st_crs.html)).

- transform:

  Optional target CRS; when given the data are projected with
  [`st_transform`](https://r-spatial.github.io/sf/reference/st_transform.html).

- make_valid:

  Logical; repair invalid geometries with
  [`st_make_valid`](https://r-spatial.github.io/sf/reference/valid.html).

- ...:

  Further arguments passed to
  [`st_read`](https://r-spatial.github.io/sf/reference/st_read.html).

## Value

An `sf` object.

## See also

[`spat_check`](https://olawaleawe.github.io/spatML/reference/spat_check.md),
[`spat_crs`](https://olawaleawe.github.io/spatML/reference/spat_crs.md)

## Examples

``` r
df <- data.frame(lon = c(3.38, 3.90, 7.49), lat = c(6.52, 7.38, 9.06),
                 city = c("Lagos", "Ibadan", "Abuja"))
cities <- spat_data(df, coords = c("lon", "lat"), crs = 4326)
cities
#> Simple feature collection with 3 features and 3 fields
#> Geometry type: POINT
#> Dimension:     XY
#> Bounding box:  xmin: 3.38 ymin: 6.52 xmax: 7.49 ymax: 9.06
#> Geodetic CRS:  WGS 84
#>    lon  lat   city          geometry
#> 1 3.38 6.52  Lagos POINT (3.38 6.52)
#> 2 3.90 7.38 Ibadan  POINT (3.9 7.38)
#> 3 7.49 9.06  Abuja POINT (7.49 9.06)

# Read a shapefile shipped with sf and project it
f <- system.file("shape/nc.shp", package = "sf")
nc <- spat_data(f, transform = 32119)
```
