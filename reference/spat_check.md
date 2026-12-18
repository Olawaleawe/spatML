# Assess the quality of a spatial dataset

Runs a battery of checks that commonly cause problems in spatial
analysis: missing or geographic coordinate reference systems, empty or
invalid geometries, duplicated locations and missing attribute values.

## Usage

``` r
spat_check(x)
```

## Arguments

- x:

  An `sf` object.

## Value

An object of class `spat_check`: a list with the number of features,
geometry types, CRS description, counts of problems, a table of missing
values and a character vector of detected issues.

## Examples

``` r
chk <- spat_check(meuse_soil)
chk
#> <spatML data check>
#>   Features       : 155
#>   Geometry types : POINT (155)
#>   CRS            : EPSG:28992
#>   Bounding box   : [178605, 329714, 181390, 333611]
#>   Issues:
#>    - 2 variables with missing values
chk$missing
#>    variable n_missing pct_missing
#> 1         x         0        0.00
#> 2         y         0        0.00
#> 3   cadmium         0        0.00
#> 4    copper         0        0.00
#> 5      lead         0        0.00
#> 6      zinc         0        0.00
#> 7      elev         0        0.00
#> 8      dist         0        0.00
#> 9        om         2        1.29
#> 10    ffreq         0        0.00
#> 11     soil         0        0.00
#> 12     lime         0        0.00
#> 13  landuse         1        0.65
#> 14   dist_m         0        0.00
```
