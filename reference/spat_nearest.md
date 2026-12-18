# Clark-Evans nearest neighbour test

Compares the mean nearest neighbour distance with its expectation under
complete spatial randomness. The ratio \\R \< 1\\ indicates clustering
and \\R \> 1\\ regularity.

## Usage

``` r
spat_nearest(x, alternative = c("two.sided", "clustered", "regular"))
```

## Arguments

- x:

  A `spat_ppp` object (or input accepted by
  [`spat_ppp`](https://olawaleawe.github.io/spatML/reference/spat_ppp.md)).

- alternative:

  `"two.sided"`, `"clustered"` or `"regular"`.

## Value

An object of class `htest`, with the nearest neighbour distances in
element `nn`.

## Details

No edge correction is applied, so the test is slightly biased towards
regularity for small patterns.

## References

Clark, P. J. and Evans, F. C. (1954). Distance to nearest neighbor as a
measure of spatial relationships in populations. *Ecology*, 35, 445-453.

## Examples

``` r
pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
spat_nearest(pp)
#> 
#>  Clark-Evans test of complete spatial randomness
#> 
#> data:  point pattern with 62 points
#> R = 0.61865, z = -5.7445, p-value = 9.221e-09
#> alternative hypothesis: two.sided
#> sample estimates:
#>     mean_nn expected_nn 
#>  0.03928432  0.06350006 
#> 
```
