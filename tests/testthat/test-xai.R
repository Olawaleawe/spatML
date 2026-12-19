ms <- meuse_soil[!is.na(meuse_soil$om), ]
m <- spat_ml(log(zinc) ~ elev + dist + ffreq, ms, "lm", validation = "block", seed = 1)

test_that("Shapley values recover exact contributions of a linear model", {
  ml <- spat_ml(log(zinc) ~ elev + dist, ms, "lm", validation = "none")
  ex <- spat_explain(ml, nsim = 100, n_background = 1000, seed = 1)
  b <- stats::coef(ml$model)
  exact <- b[["elev"]] * (ms$elev - mean(ms$elev))
  expect_gt(stats::cor(ex$shap$elev, exact), 0.99)
  gap <- rowSums(ex$shap) + ex$baseline - ex$prediction
  expect_lt(max(abs(gap)), 0.15)
})

test_that("explanations summarise, plot and map", {
  ex <- spat_explain(m, nsim = 10, seed = 1)
  expect_s3_class(ex, "spat_explain")
  expect_equal(dim(ex$shap), c(nrow(ms), 3L))
  s <- summary(ex)
  expect_true(all(c("mean_abs", "moran_I") %in% names(s)))
  expect_output(print(s), "spatial structure")
  expect_s3_class(plot(ex), "ggplot")
  expect_s3_class(plot(ex, type = "dependence", feature = "elev"), "ggplot")
  expect_s3_class(spat_xai_map(ex), "ggplot")
  expect_s3_class(spat_xai_map(ex, c("elev", "dist"), type = "value"), "ggplot")
  expect_error(spat_explain(m, features = "nope"), "unknown")
})

test_that("permutation importance ranks distance highest", {
  imp <- spat_importance(m, nsim = 5, seed = 1)
  expect_equal(nrow(imp), 3)
  expect_equal(imp$variable[1], "dist")
  expect_s3_class(plot(imp), "ggplot")
})

test_that("fairness audit and residual diagnostics", {
  fa <- spat_fairness(m, "soil")
  expect_s3_class(fa, "spat_fairness")
  expect_equal(sum(fa$table$n), nrow(ms))
  expect_true(fa$disparity[["loss_ratio"]] >= 1)
  expect_output(print(fa), "fairness")
  expect_s3_class(plot(fa, metric = "bias"), "ggplot")
  bb <- sf::st_as_sfc(sf::st_bbox(ms))
  halves <- sf::st_make_grid(bb, n = c(2, 1))
  reg <- sf::st_sf(region = c("west", "east"), geometry = halves)
  fr <- spat_fairness(m, reg, group_col = "region")
  expect_equal(sort(fr$table$group), c("east", "west"))
  dg <- spat_diagnostics(m, nsim = 19, seed = 1)
  expect_s3_class(dg, "spat_diagnostics")
  expect_true(dg$moran$I > 0)
  expect_s3_class(plot(dg), "ggplot")
})

test_that("reporting and reproducibility", {
  rp <- spat_reproducibility(m)
  expect_s3_class(rp, "spat_reproducibility")
  expect_output(print(rp), "Seed")
  f <- file.path(tempdir(), "test-report.html")
  out <- spat_report(m, file = f, render = FALSE)
  expect_true(file.exists(out))
  expect_true(any(grepl("spat_audit", readLines(out))))
})
