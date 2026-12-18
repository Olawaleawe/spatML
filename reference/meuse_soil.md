# Heavy metal concentrations in the Meuse river floodplain

Topsoil heavy metal concentrations and covariates at 155 locations in a
floodplain of the river Meuse near the village of Stein, the
Netherlands. A standard dataset for geostatistics and spatial machine
learning.

## Usage

``` r
meuse_soil
```

## Format

An `sf` object with 155 points (CRS EPSG:28992, Amersfoort / RD New,
metres) and 14 variables:

- x, y:

  Easting and northing (m).

- cadmium:

  Topsoil cadmium (ppm).

- copper:

  Topsoil copper (ppm).

- lead:

  Topsoil lead (ppm).

- zinc:

  Topsoil zinc (ppm).

- elev:

  Relative elevation above the local river bed (m).

- dist:

  Distance to the river Meuse, normalised to \[0, 1\].

- om:

  Organic matter (percent); two values missing.

- ffreq:

  Flooding frequency class (1 = once in two years, 2 = once in ten
  years, 3 = once in 50 years).

- soil:

  Soil type (1 = calcareous weakly developed meadow soils, 2 =
  non-calcareous weakly developed meadow soils, 3 = red brick soil).

- lime:

  Lime class (0 = absent, 1 = present).

- landuse:

  Land use class; one value missing.

- dist_m:

  Distance to the river (m).

## Source

Derived from the `meuse` data in the sp package. Rikken, M. G. J. and
Van Rijn, R. P. G. (1993). *Soil pollution with heavy metals*. MSc
thesis, Utrecht University; Pebesma, E. J. (2004). Multivariable
geostatistics in S: the gstat package. *Computers and Geosciences*, 30,
683-691.

## See also

[`meuse_grid`](https://olawaleawe.github.io/spatML/reference/meuse_grid.md)

## Examples

``` r
spat_map(meuse_soil, "zinc")
```
