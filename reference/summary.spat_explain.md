# Summarise Shapley explanations and their spatial structure

Summarise Shapley explanations and their spatial structure

## Usage

``` r
# S3 method for class 'spat_explain'
summary(object, w = NULL, ...)
```

## Arguments

- object:

  A `spat_explain` object.

- w:

  Optional `spat_weights`; by default six nearest neighbours (points) or
  queen contiguity (polygons) are used.

- ...:

  Unused.

## Value

A data frame with, for each feature, the mean absolute value of the
explanation (`mean_abs`, global importance), its `mean` and `sd`, and
Moran's I (with p-value) of the contributions. Significant positive
Moran's I indicates that the effect of the feature varies smoothly over
space (spatial non-stationarity of the explanation).
