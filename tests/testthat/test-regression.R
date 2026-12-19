nc <- nc_sids
nc$rate74 <- 1000 * nc$SID74 / nc$BIR74

test_that("spatial lag model matches spatialreg", {
  skip_if_not_installed("spdep")
  skip_if_not_installed("spatialreg")
  lw <- spdep::nb2listw(spdep::poly2nb(nc), style = "W")
  ours <- spat_sar(rate74 ~ nwprop74, nc, model = "lag")
  ref <- spatialreg::lagsarlm(rate74 ~ nwprop74, nc, lw, method = "eigen")
  expect_equal(ours$spatial[["estimate"]], unname(ref$rho), tolerance = 1e-4)
  expect_equal(ours$coefficients$estimate, unname(ref$coefficients), tolerance = 1e-4)
  expect_equal(ours$logLik, as.numeric(stats::logLik(ref)), tolerance = 1e-6)
  expect_equal(ours$spatial[["std_error"]], unname(ref$rho.se), tolerance = 1e-3)
  expect_equal(ours$coefficients$std_error, unname(summary(ref)$Coef[, 2]), tolerance = 1e-3)
  imp <- spatialreg::impacts(ref, listw = lw)
  expect_equal(ours$impacts$total, as.numeric(imp$total), tolerance = 1e-4)
})

test_that("spatial error model matches spatialreg", {
  skip_if_not_installed("spdep")
  skip_if_not_installed("spatialreg")
  lw <- spdep::nb2listw(spdep::poly2nb(nc), style = "W")
  ours <- spat_sar(rate74 ~ nwprop74, nc, model = "error")
  ref <- spatialreg::errorsarlm(rate74 ~ nwprop74, nc, lw, method = "eigen")
  expect_equal(ours$spatial[["estimate"]], unname(ref$lambda), tolerance = 1e-4)
  expect_equal(ours$coefficients$estimate, unname(ref$coefficients), tolerance = 1e-4)
  expect_equal(ours$spatial[["std_error"]], unname(ref$lambda.se), tolerance = 1e-3)
  expect_output(print(ours), "error model")
})

test_that("GWR reduces to OLS with an infinite bandwidth and matches weighted lm", {
  g <- spat_gwr(log(zinc) ~ sqrt(dist) + elev, meuse_soil, bandwidth = 1e9,
                kernel = "gaussian", adaptive = FALSE)
  ols <- stats::coef(lm(log(zinc) ~ sqrt(dist) + elev, meuse_soil))
  expect_equal(unlist(sf::st_drop_geometry(g$local)[1, 1:3]), ols, ignore_attr = TRUE,
               tolerance = 1e-6)
  g2 <- spat_gwr(log(zinc) ~ sqrt(dist) + elev, meuse_soil, bandwidth = 40)
  cc <- sf::st_coordinates(meuse_soil)
  d <- sqrt((cc[, 1] - cc[7, 1])^2 + (cc[, 2] - cc[7, 2])^2)
  h <- sort(d)[40] * (1 + 1e-10) + 1e-12
  wv <- ifelse(d < h, (1 - (d / h)^2)^2, 0)
  ref <- stats::coef(lm(log(zinc) ~ sqrt(dist) + elev, meuse_soil, weights = wv))
  expect_equal(unlist(sf::st_drop_geometry(g2$local)[7, 1:3]), ref, ignore_attr = TRUE)
})

test_that("GWR bandwidth selection improves on OLS", {
  g <- spat_gwr(log(zinc) ~ sqrt(dist) + elev, meuse_soil)
  expect_true(g$bandwidth >= 5 && g$bandwidth <= 155)
  expect_true(g$AICc < g$AICc_ols)
  expect_s3_class(plot(g), "ggplot")
  expect_s3_class(plot(g, terms = "elev"), "ggplot")
})
