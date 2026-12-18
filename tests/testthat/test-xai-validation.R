ms <- meuse_soil[!is.na(meuse_soil$om), ]
m <- spat_ml(log(zinc) ~ elev + dist + ffreq, ms, "lm", validation = "cluster", seed = 1)

test_that("local-reference Shapley values are additive", {
  ex <- spat_explain(m, nsim = 60, background = "local", k_local = 25, seed = 1)
  expect_length(ex$baseline, nrow(ms))
  gap <- rowSums(ex$shap) + ex$baseline - ex$prediction
  expect_lt(mean(abs(gap)), 0.05)
  expect_output(print(ex), "local")
  expect_error(spat_explain(spat_ml(log(zinc) ~ elev, sf::st_drop_geometry(ms), "lm",
                                    validation = "random", seed = 1),
                            background = "local"), "sf data")
})

test_that("spatial LIME recovers linear model coefficients", {
  ml <- spat_ml(log(zinc) ~ elev + dist, ms, "lm", validation = "none")
  sl <- spat_lime(ml, n_samples = 200, seed = 1)
  b <- stats::coef(ml$model)
  expect_equal(stats::median(sl$shap$dist), unname(b["dist"] * sd(ms$dist)), tolerance = 1e-6)
  expect_true(all(sl$fidelity > 0.99))
  sll <- spat_lime(m, n_samples = 100, k_local = 30, seed = 1)
  expect_s3_class(sll, "spat_lime")
  expect_s3_class(summary(sll), "spat_explain_summary")
  expect_s3_class(spat_xai_map(sll, "dist"), "ggplot")
  expect_output(print(sll), "LIME")
})

test_that("geographically varying importance", {
  li <- spat_local_importance(spat_explain(m, nsim = 20, seed = 1), k = 25)
  expect_s3_class(li, "sf")
  sh <- sf::st_drop_geometry(li)[, grep("^share_", names(li))]
  expect_equal(unname(rowSums(sh)), rep(1, nrow(ms)))
  expect_true(all(li$dominant %in% c("elev", "dist", "ffreq")))
  expect_s3_class(plot(li), "ggplot")
  expect_s3_class(plot(li, feature = "dist"), "ggplot")
})

test_that("conformal intervals achieve nominal coverage", {
  for (meth in c("global", "local")) {
    ci <- spat_conformal(m, level = 0.9, method = meth, group = "soil")
    expect_equal(attr(ci, "coverage"), 0.9, tolerance = 0.06)
    expect_true(all(ci$lwr <= ci$fit & ci$fit <= ci$upr))
    expect_equal(nrow(attr(ci, "group_coverage")), 3)
  }
  pr <- predict(m, ms[1:4, ], interval = "conformal", level = 0.8)
  expect_true(all(pr$width > 0))
  expect_error(spat_conformal(spat_ml(log(zinc) ~ elev, ms, "lm", validation = "none")),
               "cross-validation")
})

test_that("area of applicability flags extrapolation", {
  mg <- spat_ml(log(zinc) ~ dist + ffreq, meuse_soil, "lm", validation = "cluster", seed = 1)
  a <- spat_aoa(mg, meuse_grid)
  expect_s3_class(a, "spat_aoa")
  expect_true(a$share_inside > 0.8)
  far <- meuse_grid[1:2, ]
  far$dist <- c(5, 0.1)
  expect_equal(spat_aoa(mg, far)$result$AOA, c(FALSE, TRUE))
  expect_s3_class(plot(a), "ggplot")
  expect_s3_class(plot(a, type = "di"), "ggplot")
  ai <- spat_aoa(mg, meuse_grid[1:50, ], weights = "importance")
  expect_length(ai$result$DI, 50)
})

test_that("forward feature selection with spatial CV", {
  sel <- spat_ffs(log(zinc) ~ elev + dist + ffreq + x + y, ms, "lm", k = 5, seed = 1)
  expect_s3_class(sel, "spat_ffs")
  expect_true(length(sel$selected) >= 2)
  expect_true(all(sel$selected %in% c("elev", "dist", "ffreq", "x", "y")))
  expect_equal(sel$loss, spat_evaluate(sel$model, metrics = "RMSE")[[1]])
  expect_s3_class(plot(sel), "ggplot")
})

test_that("integrated audit scorecard", {
  au <- spat_audit(m, group = "soil", newdata = meuse_soil, nsim = 19, seed = 1)
  expect_s3_class(au, "spat_audit")
  expect_true(all(au$scorecard$status %in% c("PASS", "FLAG", "INFO")))
  expect_true(nrow(au$scorecard) >= 7)
  expect_output(print(au), "integrated model audit")
  ms$high <- factor(ms$zinc > 500, labels = c("no", "yes"))
  mc <- suppressWarnings(spat_ml(high ~ elev + dist, ms, "glm", validation = "cluster", seed = 1))
  ac <- spat_audit(mc, nsim = 19, seed = 1)
  expect_true(any(grepl("AUC", ac$scorecard$check)))
})
