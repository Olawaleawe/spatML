# Getting started with spatML: data, areal analysis, disease mapping and spatial regression

`spatML` takes the analyst *from spatial statistics to explainable and
responsible geospatial AI* through one consistent `spat_*` interface
with eight components: data management and exploration; areal and
lattice analysis; geostatistics; point patterns; spatial machine
learning; explainable spatial AI; spatial validation and diagnostics;
and reporting. This vignette introduces the data tools, the areal module
and spatial regression, using sudden infant death syndrome (SIDS) in
North Carolina.

``` r

library(spatML)
```

## 1. Preparing and checking spatial data

[`spat_data()`](https://olawaleawe.github.io/spatML/reference/spat_data.md)
reads a spatial file, converts a data frame with coordinate columns, or
passes an `sf` object through, optionally assigning or transforming the
coordinate reference system (CRS).

``` r

clinics <- data.frame(name = c("A", "B", "C"),
                      lon = c(3.38, 3.90, 7.49), lat = c(6.52, 7.38, 9.06))
spat_data(clinics, coords = c("lon", "lat"), crs = 4326)
#> Simple feature collection with 3 features and 3 fields
#> Geometry type: POINT
#> Dimension:     XY
#> Bounding box:  xmin: 3.38 ymin: 6.52 xmax: 7.49 ymax: 9.06
#> Geodetic CRS:  WGS 84
#>   name  lon  lat          geometry
#> 1    A 3.38 6.52 POINT (3.38 6.52)
#> 2    B 3.90 7.38  POINT (3.9 7.38)
#> 3    C 7.49 9.06 POINT (7.49 9.06)
```

Before analysis,
[`spat_check()`](https://olawaleawe.github.io/spatML/reference/spat_check.md)
screens for common problems: missing or geographic CRS, empty or invalid
geometries, duplicated locations and missing values.

``` r

spat_check(nc_sids)
#> <spatML data check>
#>   Features       : 100
#>   Geometry types : MULTIPOLYGON (100)
#>   CRS            : EPSG:32119
#>   Bounding box   : [123829.81,  14740.06, 930518.62, 318255.54]
#>   No issues detected.
spat_crs(nc_sids)[c("name", "epsg", "units")]
#> $name
#> [1] "NAD83 / North Carolina"
#> 
#> $epsg
#> [1] 32119
#> 
#> $units
#> [1] "metre"
```

## 2. Exploring spatial structure

[`spat_explore()`](https://olawaleawe.github.io/spatML/reference/spat_explore.md)
combines descriptive statistics with a global Moran’s I for every
numeric variable, so distribution and spatial dependence are assessed
together. Neighbours default to queen contiguity for polygons.

``` r

nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
spat_explore(nc_sids, vars = c("rate74", "nwprop74", "BIR74"))
#> <spatML exploratory summary>
#>  variable   n missing     mean       sd      min   median      max skewness
#>    rate74 100       0    2.050    1.570 0.00e+00    1.860 9.55e+00    1.480
#>  nwprop74 100       0    0.312    0.209 1.49e-03    0.305 7.73e-01    0.205
#>     BIR74 100       0 3300.000 3850.000 2.48e+02 2180.000 2.16e+04    2.790
#>  moran_I  moran_p sig
#>    0.231 7.84e-05 ***
#>    0.723 2.47e-29 ***
#>    0.139 8.07e-03  **
#> Moran's I: randomisation p-value; *** <0.001 ** <0.01 * <0.05 . <0.1
```

``` r

spat_map(nc_sids, "rate74", title = "SIDS deaths per 1000 births, 1974-78",
         palette = "magma")
```

![](spatML_files/figure-html/unnamed-chunk-5-1.png)

## 3. Neighbours and spatial weights

Spatial statistics rest on a definition of who is a neighbour of whom.
[`spat_neighbors()`](https://olawaleawe.github.io/spatML/reference/spat_neighbors.md)
supports queen and rook contiguity, k nearest neighbours and distance
bands;
[`spat_weights()`](https://olawaleawe.github.io/spatML/reference/spat_weights.md)
turns them into row-standardised (`"W"`), binary (`"B"`) or globally
standardised (`"C"`) weights.

``` r

nb <- spat_neighbors(nc_sids, type = "queen")
nb
#> <spatML neighbours>
#>   Type            : queen
#>   Observations    : 100
#>   Links           : 490
#>   Avg. neighbours : 4.90 (min 2, max 9)
w <- spat_weights(nb, style = "W")
```

## 4. Global and local spatial autocorrelation

``` r

mi <- spat_moran(nc_sids, w, var = "rate74", nsim = 499, seed = 2024)
mi
#> <Global Moran's I>
#>   Variable      : rate74 (n = 100)
#>   Moran's I     : 0.2309   E[I] = -0.0101   Var[I] = 0.004065
#>   z (randomisation) = 3.780, p = 7.839e-05 (greater)
#>   Permutation test: p = 0.002 (499 simulations)
```

The permutation distribution shows how unusual the observed clustering
is under spatial randomness.

``` r

plot(mi)
```

![](spatML_files/figure-html/unnamed-chunk-8-1.png)

Local indicators of spatial association (LISA) locate the clusters.
Inference uses conditional permutations, and the false discovery rate
can be controlled with `p_adjust`.

``` r

lisa <- spat_local(nc_sids, w, var = "rate74", nsim = 499, seed = 2024)
table(lisa$cluster)
#> 
#>       High-High         Low-Low        High-Low        Low-High Not significant 
#>               5               9               3               2              81
plot(lisa)
```

![](spatML_files/figure-html/unnamed-chunk-9-1.png)

Getis-Ord Gi\* statistics give an alternative hot spot view.

``` r

hs <- spat_getis(nc_sids, spat_weights(nb, "B"), var = "rate74")
plot(hs)
```

![](spatML_files/figure-html/unnamed-chunk-10-1.png)

## 5. Disease mapping

Raw rates are unstable in counties with few births.
[`spat_disease()`](https://olawaleawe.github.io/spatML/reference/spat_disease.md)
computes expected counts by indirect standardisation, standardised
morbidity ratios (SMR) with exact Poisson confidence intervals, and
empirical Bayes relative risks that borrow strength from the overall
mean (`smooth = "global"`) or from neighbouring counties
(`smooth = "local"`).

``` r

dm <- spat_disease(nc_sids, observed = "SID74", population = "BIR74",
                   smooth = "local", w = w)
head(sf::st_drop_geometry(dm)[, c("name", "observed", "expected", "smr",
                                  "smr_lower", "smr_upper", "eb_rr")])
#>          name observed  expected       smr  smr_lower smr_upper     eb_rr
#> 1        Ashe        1 2.2053964 0.4534332 0.01147994  2.526368 0.4908507
#> 2   Alleghany        0 0.9844437 0.0000000 0.00000000  3.747172 0.6252473
#> 3       Surry        5 6.4443663 0.7758715 0.25192336  1.810625 0.4818464
#> 4   Currituck        1 1.0268940 0.9738103 0.02465474  5.425724 0.3761944
#> 5 Northampton        9 2.8724732 3.1331885 1.43269330  5.947768 2.4810907
#> 6    Hertford        7 2.9351380 2.3848964 0.95885204  4.913798 2.3572242
```

``` r

plot(dm)
```

![](spatML_files/figure-html/unnamed-chunk-12-1.png)

Smoothing shrinks the extreme ratios of small counties towards their
neighbourhood level, while well-estimated ratios hardly move:

``` r

c(var_smr = var(dm$smr), var_eb = var(dm$eb_rr))
#>   var_smr    var_eb 
#> 0.6057890 0.2848605
```

## 6. Spatial regression

Does the share of non-white births explain the SIDS rate, and is there
spatial dependence left once it is accounted for?
[`spat_sar()`](https://olawaleawe.github.io/spatML/reference/spat_sar.md)
fits the spatial lag and spatial error models by maximum likelihood.

``` r

lag <- spat_sar(rate74 ~ nwprop74, nc_sids, w, model = "lag")
lag
#> <Spatial lag model (maximum likelihood)>
#>   Formula: rate74 ~ nwprop74   n = 100
#>         term estimate std_error     z   p_value sig
#>  (Intercept)   0.6154    0.2695 2.283 2.241e-02   *
#>     nwprop74   4.2330    0.7487 5.654 1.568e-08 ***
#>   rho = 0.0528 (SE 0.1330, z = 0.40, p = 0.692)
#>   LR test vs OLS: 0.150, p = 0.698
#>   logLik = -166.086, AIC = 340.173 (OLS AIC = 338.323)
#>   Residual Moran's I = 0.0445 (p = 0.195)
#>   Impacts (average effects):
#>      term direct indirect total
#>  nwprop74  4.236   0.2333 4.469
err <- spat_sar(rate74 ~ nwprop74, nc_sids, w, model = "error")
c(AIC_lag = lag$AIC, AIC_error = err$AIC, AIC_ols = lag$AIC_ols)
#>   AIC_lag AIC_error   AIC_ols 
#>  340.1728  339.3054  338.3231
```

The likelihood ratio tests and the residual Moran’s I show whether a
spatial term is needed once the covariate is included. For the lag
model, the impacts separate the direct effect of a county’s own
covariate from the indirect (spillover) effect through its neighbours.

Geographically weighted regression asks a different question: does the
*relationship itself* vary across the state?

``` r

g <- spat_gwr(rate74 ~ nwprop74, nc_sids)
g
#> <Geographically weighted regression>
#>   Formula   : rate74 ~ nwprop74   n = 100
#>   Kernel    : bisquare, adaptive bandwidth = 60 neighbours (CV)
#>   Effective number of parameters: 6.60
#>   R2 = 0.4413   AICc = 331.838 (global OLS AICc = 338.573)
#>   Summary of local coefficients (global OLS in last column):
#>               min       q1 median     q3   max global
#> Intercept -0.5821 -0.07552 0.3191 0.6479 0.737 0.6773
#> nwprop74   4.0060  5.17900 5.7550 6.2140 7.372 4.3780
plot(g, terms = "nwprop74")
```

![](spatML_files/figure-html/unnamed-chunk-15-1.png)

## Where next

- [`vignette("geostatistics", package = "spatML")`](https://olawaleawe.github.io/spatML/articles/geostatistics.md):
  variograms, kriging and point patterns.
- [`vignette("spatial-ml", package = "spatML")`](https://olawaleawe.github.io/spatML/articles/spatial-ml.md):
  learners, spatial cross-validation, benchmarking and feature
  selection.
- [`vignette("explainable-ai", package = "spatML")`](https://olawaleawe.github.io/spatML/articles/explainable-ai.md):
  Shapley values with local references, spatial LIME and geographically
  varying importance.
- [`vignette("responsible-ai", package = "spatML")`](https://olawaleawe.github.io/spatML/articles/responsible-ai.md):
  fairness, conformal intervals, area of applicability and the
  integrated audit.
- [`vignette("simulation-study", package = "spatML")`](https://olawaleawe.github.io/spatML/articles/simulation-study.md):
  a simulation study of cross-validation designs.
