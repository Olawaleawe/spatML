# Evaluate missing values in spatial data

Tabulates missing values per variable and, optionally, tests whether
missingness is spatially clustered using Moran's I of the missingness
indicator. Spatially clustered missingness suggests data are not missing
completely at random.

## Usage

``` r
spat_missing(x, vars = NULL, w = NULL)
```

## Arguments

- x:

  An `sf` object or data frame.

- vars:

  Optional character vector of variables to examine.

- w:

  Optional `spat_weights` object. When supplied, Moran's I of the
  missingness indicator is reported for variables with missing data.

## Value

A data frame with columns `variable`, `n_missing`, `pct_missing` and, if
`w` is given, `moran_I` and `p_value`.

## Examples

``` r
spat_missing(meuse_soil)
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
