# Prediction grid for the Meuse floodplain

A regular 40 m grid of 3103 points covering the Meuse study area, with
covariates available everywhere, for mapping predictions.

## Usage

``` r
meuse_grid
```

## Format

An `sf` object with 3103 points (CRS EPSG:28992) and variables `x`, `y`,
`dist` (normalised distance to the river), `ffreq` (flooding frequency
class) and `soil` (soil type), coded as in
[`meuse_soil`](https://olawaleawe.github.io/spatML/reference/meuse_soil.md).

## Source

Derived from the `meuse.grid` data in the sp package.

## Examples

``` r
nrow(meuse_grid)
#> [1] 3103
```
