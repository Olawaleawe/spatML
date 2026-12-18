# Simulation study: how well do cross-validation designs estimate mapping error?

A map made by a machine learning model will be used everywhere in the
study area, so the quantity of interest is the prediction error *over
the whole area*. Field data, however, are rarely spread evenly: they are
often clustered around sites that are easy to reach. This vignette uses
[`spat_simulate()`](https://olawaleawe.github.io/spatML/reference/spat_simulate.md)
to compare how random, block and cluster cross-validation estimate the
true mapping error when the truth is known.

## Design

In each of 20 replicates we

1.  simulate a population of 1000 locations in the unit square with two
    covariates and a Gaussian random field (exponential covariance,
    range 0.15, nugget 0.1);
2.  draw a clustered training sample: the 40 nearest locations to each
    of 5 random centres (200 observations);
3.  fit a random forest with the covariates and the coordinates as
    predictors, and estimate its RMSE by random, block and cluster
    5-fold cross-validation;
4.  compute the true RMSE of the model fitted to all training data on
    the 800 locations that were not sampled.

``` r

library(spatML)

one_rep <- function(r) {
  pop <- spat_simulate(n = 1000, range = 0.15, sill = 1, nugget = 0.1, seed = r)
  cc <- sf::st_coordinates(pop)
  set.seed(100 + r)
  centres <- cc[sample(nrow(cc), 5), ]
  idx <- unique(unlist(lapply(seq_len(5), function(i)
    order((cc[, 1] - centres[i, 1])^2 + (cc[, 2] - centres[i, 2])^2)[1:40])))
  train <- pop[idx, ]
  target <- pop[-idx, ]
  f <- y ~ x1 + x2 + cx + cy
  est <- vapply(c("random", "block", "cluster"), function(v)
    spat_ml(f, train, "ranger", validation = v, k = 5, seed = r,
            num.trees = 150)$metrics[["RMSE"]], numeric(1))
  m <- spat_ml(f, train, "ranger", validation = "none", seed = r, num.trees = 150)
  true <- sqrt(mean((predict(m, target) - target$y)^2))
  data.frame(rep = r, design = names(est), estimate = est, true = true)
}

res <- do.call(rbind, lapply(1:20, one_rep))
res$error <- res$estimate - res$true
res$relative_error <- res$error / res$true
```

One replicate’s training sample and population:

``` r

pop <- spat_simulate(n = 1000, range = 0.15, sill = 1, nugget = 0.1, seed = 1)
spat_map(pop, "field", title = "Simulated spatial field (replicate 1)",
         palette = "diverging", point_size = 1)
```

![](simulation-study_files/figure-html/unnamed-chunk-2-1.png)

## Results

``` r

summ <- aggregate(cbind(estimate, true, error, relative_error) ~ design, res, mean)
summ$rmse_of_estimate <- tapply(res$error^2, res$design, function(e) sqrt(mean(e)))[summ$design]
summ[order(abs(summ$error)), ]
#>    design  estimate     true       error relative_error rmse_of_estimate
#> 1   block 1.0098672 1.089429 -0.07956194    -0.06625707        0.1969639
#> 2 cluster 1.3648728 1.089429  0.27544368     0.25342553        0.3923013
#> 3  random 0.7398535 1.089429 -0.34957566    -0.31452126        0.3656993
```

``` r

library(ggplot2)
res$design <- factor(res$design, levels = c("random", "block", "cluster"))
ggplot(res, aes(x = design, y = relative_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(fill = "grey90", outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.6, colour = "#2C7BB6") +
  labs(title = "Error of cross-validated RMSE relative to the true mapping RMSE",
       x = "Cross-validation design", y = "(estimated - true) / true") +
  theme_minimal()
```

![](simulation-study_files/figure-html/unnamed-chunk-4-1.png)

## Interpretation

- **Random cross-validation is optimistic.** With clustered samples,
  every held-out point has close neighbours in the training set, so
  random cross-validation measures interpolation within the sampled
  clusters, not prediction across the map.
- **Spatial designs remove most of this bias, but can overshoot.** Block
  cross-validation comes closest here. Leaving out whole sampling
  clusters forces extrapolation further than the map itself requires, so
  it is pessimistic. No single design is right for every sampling
  configuration (Wadoux et al. 2021); the choice should reflect how far
  prediction locations lie from the data, which
  [`spat_aoa()`](https://olawaleawe.github.io/spatML/reference/spat_aoa.md)
  helps to assess.
- **Practical recommendation.** Report spatial cross-validation
  alongside random cross-validation, choose block sizes close to the
  range of residual autocorrelation
  ([`spat_varfit()`](https://olawaleawe.github.io/spatML/reference/spat_varfit.md)),
  and state the area of applicability of the resulting map.

The same template can be adapted to other learners, sample sizes, ranges
of autocorrelation or sampling designs by changing the arguments of
[`spat_simulate()`](https://olawaleawe.github.io/spatML/reference/spat_simulate.md)
and
[`spat_ml()`](https://olawaleawe.github.io/spatML/reference/spat_ml.md).

## References

Roberts, D. R. et al. (2017). Cross-validation strategies for data with
temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*,
40, 913-929.

Wadoux, A. M. J.-C., Heuvelink, G. B. M., de Bruin, S. and Brus, D. J.
(2021). Spatial cross-validation is not the right way to evaluate map
accuracy. *Ecological Modelling*, 457, 109692.
