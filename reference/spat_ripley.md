# Ripley's K and L functions

Estimates Ripley's K function with translation edge correction for a
rectangular window, the variance-stabilised L function \\L(r) =
\sqrt{K(r)/\pi}\\, and pointwise Monte Carlo envelopes under complete
spatial randomness (CSR).

## Usage

``` r
spat_ripley(x, r = NULL, nsim = 99, seed = NULL)
```

## Arguments

- x:

  A `spat_ppp` object (or input accepted by
  [`spat_ppp`](https://olawaleawe.github.io/spatML/reference/spat_ppp.md)).

- r:

  Distances at which to evaluate. Defaults to 100 values up to a quarter
  of the shorter window side.

- nsim:

  Number of CSR simulations for envelopes (0 to skip).

- seed:

  Optional random seed.

## Value

A data frame of class `spat_ripley` with columns `r`, `K`, `K_theo`,
`L`, and, if `nsim > 0`, `L_lo` and `L_hi`.

## References

Ripley, B. D. (1977). Modelling spatial patterns. *Journal of the Royal
Statistical Society B*, 39, 172-212.

## Examples

``` r
pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
rk <- spat_ripley(pp, nsim = 39, seed = 1)
plot(rk)
```
