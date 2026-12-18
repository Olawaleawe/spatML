pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))

test_that("Poisson point process regression matches spatstat", {
  fit <- spat_ppm(pp, ~ x + y)
  expect_s3_class(fit, "spat_ppm")
  expect_equal(nrow(fit$coefficients), 3)
  skip_if_not_installed("spatstat.model")
  skip_if_not_installed("spatstat.geom")
  X <- spatstat.geom::ppp(redwood_saplings$x, redwood_saplings$y, c(0, 1), c(0, 1))
  ref <- spatstat.model::ppm(X, trend = ~ x + y, nd = 64)
  expect_equal(fit$coefficients$estimate, unname(stats::coef(ref)), tolerance = 0.01)
})

test_that("point process covariates and intensity", {
  fit <- spat_ppm(pp, ~ dens, covariates = list(dens = function(x, y) x * y))
  lam <- fit$intensity(c(0.2, 0.8), c(0.2, 0.8))
  expect_length(lam, 2)
  expect_true(all(lam > 0))
  expect_s3_class(plot(fit), "ggplot")
  homog <- spat_ppm(pp, ~ 1)
  expect_equal(exp(homog$coefficients$estimate), 62, tolerance = 1e-6)
})

test_that("simulated data are spatially autocorrelated", {
  sim <- spat_simulate(n = 150, range = 0.2, seed = 1)
  expect_s3_class(sim, "sf")
  expect_true(spat_moran(sim, var = "field", nsim = 0)$I > 0.3)
  b <- spat_simulate(n = 100, binary = TRUE, seed = 2)
  expect_equal(levels(b$y), c("no", "yes"))
  expect_identical(spat_simulate(50, seed = 3)$y, spat_simulate(50, seed = 3)$y)
})
