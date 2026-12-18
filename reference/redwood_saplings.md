# Locations of California redwood saplings

Locations of 62 seedlings and saplings of California redwood trees in a
square sampling region, rescaled to the unit square. The pattern is
strongly clustered and is a classic example for point pattern analysis.

## Usage

``` r
redwood_saplings
```

## Format

A data frame with 62 rows and columns `x` and `y` (coordinates in the
unit square \\\[0, 1\] \times \[0, 1\]\\).

## Source

Derived from the `redwood` data in the spatstat.data package (shifted to
the unit square). Strauss, D. J. (1975). A model for clustering.
*Biometrika*, 62, 467-475; Ripley, B. D. (1977). Modelling spatial
patterns. *Journal of the Royal Statistical Society B*, 39, 172-212.

## Examples

``` r
plot(spat_ppp(redwood_saplings, window = c(0, 1, 0, 1)))
```
