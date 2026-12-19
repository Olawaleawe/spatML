ms <- meuse_soil[!is.na(meuse_soil$om), ]

test_that("spatial features are added", {
  f <- spat_features(ms, rotations = c(45), lag_vars = "elev", density_radius = 300)
  expect_true(all(c("coord_x", "coord_y", "coord_rot45", "lag_elev",
                    "local_density") %in% names(f)))
  expect_equal(f$coord_rot45, (f$x + f$y) * cos(pi / 4))
  riv <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(179000, 330000)),
                                         crs = sf::st_crs(ms)))
  f2 <- spat_features(ms, coords = FALSE, dist_to = list(pt = riv))
  expect_true("dist_pt" %in% names(f2))
})

test_that("spatial folds are balanced and reproducible", {
  a <- spat_folds(ms, k = 5, method = "block", seed = 1)
  b <- spat_folds(ms, k = 5, method = "block", seed = 1)
  expect_identical(a, b)
  expect_equal(length(unique(a)), 5)
  expect_true(min(table(a)) > 10)
  cl <- spat_folds(ms, k = 4, method = "cluster", seed = 1)
  expect_equal(length(unique(cl)), 4)
  expect_error(spat_folds(ms, k = 5, block_size = 1e6), "blocks")
  expect_s3_class(plot(a), "ggplot")
})

test_that("spat_ml fits and cross-validates linear models", {
  m <- spat_ml(log(zinc) ~ elev + sqrt(dist), ms, "lm", validation = "block", seed = 1)
  expect_s3_class(m, "spat_ml")
  expect_false(anyNA(m$cv$predicted))
  expect_true(m$metrics[["R2"]] > 0.4)
  expect_output(print(m), "spatML model")
  expect_output(summary(m), "Per-fold")
  p <- predict(m, meuse_soil[1:3, ])
  expect_length(p, 3)
  expect_equal(spat_evaluate(m), m$metrics)
  expect_s3_class(plot(m), "ggplot")
  b <- spat_ml(log(zinc) ~ elev + sqrt(dist), ms, "lm", validation = "cluster",
               buffer = 150, seed = 1)
  expect_true(b$mean_train_size < m$n)
  expect_warning(spat_ml(log(zinc) ~ om, meuse_soil, "lm", validation = "random",
                         seed = 1), "missing")
})

test_that("custom learners and evaluation metrics", {
  mean_learner <- list(label = "mean",
    fit = function(formula, data, ...) mean(model.response(model.frame(formula, data))),
    predict = function(object, newdata) rep(object, nrow(newdata)))
  m <- spat_ml(log(zinc) ~ elev, ms, mean_learner, validation = "random", seed = 2)
  expect_equal(m$algorithm, "mean")
  ev <- spat_evaluate(observed = 1:10, predicted = 1:10)
  expect_equal(unname(ev[c("RMSE", "MAE", "R2", "bias", "r", "CCC")]),
               c(0, 0, 1, 0, 1, 1))
  cmp <- spat_compare(a = m, b = spat_ml(log(zinc) ~ elev, ms, "lm", seed = 1))
  expect_s3_class(cmp, "spat_compare")
  expect_equal(nrow(cmp), 2)
  expect_s3_class(plot(cmp), "ggplot")
})

test_that("random forests via ranger", {
  skip_if_not_installed("ranger")
  m <- spat_ml(log(zinc) ~ elev + dist + ffreq, ms, "ranger", validation = "cluster",
               k = 4, seed = 1, num.trees = 100)
  m2 <- spat_ml(log(zinc) ~ elev + dist + ffreq, ms, "ranger", validation = "cluster",
                k = 4, seed = 1, num.trees = 100)
  expect_identical(m$cv, m2$cv)
  expect_true(m$metrics[["R2"]] > 0.5)
  q <- spat_ml(log(zinc) ~ dist + ffreq, ms, "ranger", validation = "none",
               quantreg = TRUE, num.trees = 100, seed = 1)
  pi <- predict(q, meuse_grid[1:5, ], interval = "quantile", level = 0.8)
  expect_true(all(pi$lwr <= pi$upr))
  expect_error(predict(m, ms[1:2, ], interval = "quantile"), "quantreg")
})
