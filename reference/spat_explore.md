# Exploratory spatial data analysis

Computes descriptive statistics for numeric variables together with a
global Moran's I for each, giving a one-table overview of both the
distribution and the spatial structure of the data.

## Usage

``` r
spat_explore(x, vars = NULL, w = NULL)
```

## Arguments

- x:

  An `sf` object.

- vars:

  Optional character vector of numeric variables. Defaults to all
  numeric columns.

- w:

  A `spat_weights` object. If `NULL`, queen contiguity (polygons) or six
  nearest neighbours (points) with row standardisation is used.

## Value

A data frame of class `spat_explore` with one row per variable: `n`,
`missing`, `mean`, `sd`, `min`, `median`, `max`, `skewness`, `moran_I`,
`moran_p`.

## Examples

``` r
spat_explore(meuse_soil, vars = c("zinc", "copper", "elev", "dist"))
#> <spatML exploratory summary>
#>  variable   n missing   mean      sd    min  median     max skewness moran_I
#>      zinc 155       0 470.00 367.000 113.00 326.000 1840.00    1.470   0.444
#>    copper 155       0  40.30  23.700  14.00  31.000  128.00    1.400   0.382
#>      elev 155       0   8.17   1.060   5.18   8.180   10.50   -0.255   0.435
#>      dist 155       0   0.24   0.198   0.00   0.212    0.88    0.836   0.780
#>   moran_p sig
#>  3.49e-26 ***
#>  5.93e-20 ***
#>  5.86e-25 ***
#>  6.92e-75 ***
#> Moran's I: randomisation p-value; *** <0.001 ** <0.01 * <0.05 . <0.1
```
