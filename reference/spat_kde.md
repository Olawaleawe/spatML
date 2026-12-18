# Kernel estimate of point pattern intensity

Estimates the first-order intensity surface with an isotropic Gaussian
kernel. Edge effects are corrected exactly for the rectangular window by
dividing by the kernel mass falling inside the window (Diggle 1985).

## Usage

``` r
spat_kde(x, bandwidth = NULL, n = 128, edge = TRUE)
```

## Arguments

- x:

  A `spat_ppp` object (or input accepted by
  [`spat_ppp`](https://olawaleawe.github.io/spatML/reference/spat_ppp.md)).

- bandwidth:

  Kernel standard deviation. Defaults to Scott's rule \\\bar\sigma
  n^{-1/6}\\.

- n:

  Grid resolution (number of cells along each axis).

- edge:

  Logical; apply edge correction.

## Value

An object of class `spat_kde`: a data frame with `x`, `y` and
`intensity` (points per unit area), with attributes `bandwidth` and
`pattern`.

## References

Diggle, P. J. (1985). A kernel method for smoothing point process data.
*Applied Statistics*, 34, 138-147.

## Examples

``` r
pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
kd <- spat_kde(pp, bandwidth = 0.07)
plot(kd)
```
