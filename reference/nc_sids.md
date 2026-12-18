# Sudden infant death syndrome in North Carolina counties

Counts of live births and sudden infant death syndrome (SIDS) deaths in
the 100 counties of North Carolina for 1974-1978 and 1979-1984, a
classic dataset for disease mapping and areal spatial statistics.

## Usage

``` r
nc_sids
```

## Format

An `sf` object with 100 county polygons (CRS EPSG:32119, NAD83 / North
Carolina, metres) and 10 variables:

- name:

  County name.

- fips:

  County FIPS code.

- BIR74:

  Live births, 1974-78.

- SID74:

  SIDS deaths, 1974-78.

- NWBIR74:

  Non-white live births, 1974-78.

- nwprop74:

  Proportion of non-white births, 1974-78.

- BIR79:

  Live births, 1979-84.

- SID79:

  SIDS deaths, 1979-84.

- NWBIR79:

  Non-white live births, 1979-84.

- nwprop79:

  Proportion of non-white births, 1979-84.

## Source

Derived from the `nc.shp` file distributed with the sf package. Original
data: Symons, M. J., Grimson, R. C. and Yuan, Y. C. (1983). Clustering
of rare events. *Biometrics*, 39, 193-205; Cressie, N. (1993).
*Statistics for Spatial Data*, Wiley.

## Examples

``` r
spat_map(nc_sids, "SID74")
```
