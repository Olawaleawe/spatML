# Inspect or transform the coordinate reference system

Inspect or transform the coordinate reference system

## Usage

``` r
spat_crs(x, to = NULL)
```

## Arguments

- x:

  An `sf` object.

- to:

  Optional target CRS (EPSG code, WKT or `crs` object). If `NULL` the
  current CRS is described.

## Value

If `to` is `NULL`, a list describing the CRS (name, EPSG code, whether
it is geographic and its linear units); otherwise the transformed `sf`
object.

## Examples

``` r
spat_crs(nc_sids)
#> $name
#> [1] "NAD83 / North Carolina"
#> 
#> $epsg
#> [1] 32119
#> 
#> $longlat
#> [1] FALSE
#> 
#> $units
#> [1] "metre"
#> 
nc_ll <- spat_crs(nc_sids, to = 4326)
```
