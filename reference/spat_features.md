# Spatial feature engineering for machine learning

Adds features that let non-spatial learners (random forests, boosting,
linear models) exploit spatial structure: coordinates, oblique (rotated)
coordinates, spatially lagged covariates, distances to reference
features and local point density.

## Usage

``` r
spat_features(
  x,
  coords = TRUE,
  rotations = NULL,
  lag_vars = NULL,
  w = NULL,
  dist_to = NULL,
  density_radius = NULL
)
```

## Arguments

- x:

  An `sf` object.

- coords:

  Logical; add `coord_x` and `coord_y`.

- rotations:

  Numeric vector of angles in degrees for oblique geographic coordinates
  \\x\cos\theta + y\sin\theta\\ (Moller et al. 2020), added as
  `coord_rot<angle>`.

- lag_vars:

  Character vector of numeric variables whose spatial lag is added as
  `lag_<var>`.

- w:

  A `spat_weights` object for the lags. Built automatically when `NULL`.

- dist_to:

  A named list of `sf` objects; for each, the distance from every
  observation to the nearest feature is added as `dist_<name>`.

- density_radius:

  Optional radius; the number of other observations within this distance
  is added as `local_density`.

## Value

`x` with the new feature columns appended.

## References

Moller, A. B., Beucher, A. M., Pouladi, N. and Greve, M. H. (2020).
Oblique geographic coordinates as covariates for digital soil mapping.
*SOIL*, 6, 269-289.

## Examples

``` r
mf <- spat_features(meuse_soil, rotations = c(30, 60),
                    lag_vars = c("elev", "dist"), density_radius = 300)
names(mf)
#>  [1] "x"             "y"             "cadmium"       "copper"       
#>  [5] "lead"          "zinc"          "elev"          "dist"         
#>  [9] "om"            "ffreq"         "soil"          "lime"         
#> [13] "landuse"       "dist_m"        "geometry"      "coord_x"      
#> [17] "coord_y"       "coord_rot30"   "coord_rot60"   "lag_elev"     
#> [21] "lag_dist"      "local_density"
```
