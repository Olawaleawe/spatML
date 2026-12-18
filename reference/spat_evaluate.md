# Predictive performance metrics

Predictive performance metrics

## Usage

``` r
spat_evaluate(
  object = NULL,
  observed = NULL,
  predicted = NULL,
  task = NULL,
  metrics = NULL,
  threshold = 0.5
)
```

## Arguments

- object:

  Optional `spat_ml` object; its cross-validated predictions are
  evaluated.

- observed, predicted:

  Numeric vectors (used when `object` is `NULL`). For classification,
  `observed` is 0/1 and `predicted` the probability of class 1.

- task:

  `"regression"` or `"classification"`.

- metrics:

  Metrics to return. Regression: `"RMSE"`, `"MAE"`, `"R2"` (model
  efficiency, \\1 - SSE/SST\\), `"bias"` (mean of predicted minus
  observed), `"r"` (Pearson correlation), `"CCC"` (Lin's concordance
  correlation). Classification: `"AUC"`, `"Brier"`, `"logloss"`,
  `"accuracy"`, `"sensitivity"`, `"specificity"`, `"bias"` (mean
  predicted probability minus observed event rate).

- threshold:

  Classification threshold for accuracy, sensitivity and specificity.

## Value

A named numeric vector.

## Examples

``` r
spat_evaluate(observed = c(1, 2, 3, 4), predicted = c(1.1, 1.9, 3.2, 3.7))
#>       RMSE        MAE         R2       bias          r        CCC 
#>  0.1936492  0.1750000  0.9700000 -0.0250000  0.9873240  0.9837838 
spat_evaluate(observed = c(0, 0, 1, 1), predicted = c(0.1, 0.6, 0.4, 0.9),
              task = "classification")
#>         AUC       Brier     logloss    accuracy sensitivity specificity 
#>   0.7500000   0.1850000   0.5108256   0.5000000   0.5000000   0.5000000 
```
