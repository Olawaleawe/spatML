# Construct spatial neighbourhood structures

Builds a list of neighbours for each observation using polygon
contiguity, k nearest neighbours or a distance band.

## Usage

``` r
spat_neighbors(
  x,
  type = c("queen", "rook", "knn", "distance"),
  k = 4L,
  d = NULL,
  symmetric = FALSE
)
```

## Arguments

- x:

  An `sf` object (polygons or points) or a two-column coordinate matrix
  (for `"knn"` and `"distance"`).

- type:

  One of `"queen"` (shared boundary point), `"rook"` (shared boundary
  edge), `"knn"` (k nearest neighbours) or `"distance"` (all
  observations within distance `d`).

- k:

  Number of neighbours for `type = "knn"`.

- d:

  Upper distance bound for `type = "distance"`, in CRS units (metres for
  geographic coordinates).

- symmetric:

  Logical; for `"knn"`, make the relation symmetric (if i is a neighbour
  of j then j is a neighbour of i).

## Value

An object of class `spat_nb`: a list with one integer vector of
neighbour indices per observation, with attributes `type` and `coords`.

## Details

Contiguity is computed with
[`st_relate`](https://r-spatial.github.io/sf/reference/st_relate.html)
using the DE-9IM patterns `"F***T****"` (queen) and `"F***1****"`
(rook). For geographic coordinates, distances are great circle distances
in metres. Observations without neighbours (islands) are reported with a
warning and receive zero weights later.

## Examples

``` r
nb <- spat_neighbors(nc_sids, type = "queen")
nb
#> <spatML neighbours>
#>   Type            : queen
#>   Observations    : 100
#>   Links           : 490
#>   Avg. neighbours : 4.90 (min 2, max 9)
nb_knn <- spat_neighbors(meuse_soil, type = "knn", k = 5)
```
