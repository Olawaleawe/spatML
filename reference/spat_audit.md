# Integrated audit of a spatial model

Runs a battery of checks that a spatial prediction model should pass
before its results are reported or used for decisions, and summarises
them in a scorecard: whether validation was spatial, predictive skill,
residual spatial autocorrelation, calibration, geographic fairness,
prediction interval coverage overall and by group, and the share of
prediction locations inside the area of applicability.

## Usage

``` r
spat_audit(
  object,
  group = NULL,
  group_col = NULL,
  newdata = NULL,
  level = 0.9,
  nsim = 199,
  seed = NULL
)
```

## Arguments

- object:

  A `spat_ml` object.

- group:

  Optional grouping for fairness and coverage checks (as in
  [`spat_fairness`](https://olawaleawe.github.io/spatML/reference/spat_fairness.md)).

- group_col:

  Label column when `group` is a polygon layer.

- newdata:

  Optional prediction locations for the area of applicability check.

- level:

  Nominal coverage of conformal intervals (regression).

- nsim:

  Permutations for the residual Moran test.

- seed:

  Optional random seed.

## Value

An object of class `spat_audit` with a `scorecard` data frame (check,
value, criterion, status) and the component results.

## Examples

``` r
m <- spat_ml(log(zinc) ~ sqrt(dist) + ffreq + soil, meuse_soil, "lm",
             validation = "block", seed = 1)
spat_audit(m, group = "soil", newdata = meuse_grid, nsim = 99, seed = 1)
#> <spatML integrated model audit>
#>   Status Check                                        Value                 Criterion
#>   PASS   Validation design                            block                 spatial (block/cluster/environmental/buffered)
#>   PASS   Predictive skill (CV R2)                     0.637                 > 0
#>   FLAG   Residual spatial autocorrelation             I = 0.388, p = <2e-16 p >= 0.05
#>   PASS   Calibration slope                            0.924                 0.8 to 1.2
#>   FLAG   Fairness: RMSE ratio across groups           1.62                  <= 1.5
#>   PASS   Fairness: error differences (Kruskal-Wallis) p = 0.17              p >= 0.05
#>   PASS   Conformal interval coverage                  0.916                 within 0.05 of 0.90
#>   PASS   Coverage: worst group                        0.897 (1)             >= 0.80
#>   FLAG   Area of applicability                        89.9% inside          >= 90%
#> 
#>   3 check(s) flagged.
```
