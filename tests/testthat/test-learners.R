ms <- meuse_soil[!is.na(meuse_soil$om), ]
fo <- spat_folds(ms, k = 4, method = "cluster", seed = 1)
ms$high <- factor(ms$zinc > 500, labels = c("no", "yes"))

test_that("learner registry lists all learners", {
  lt <- spat_learners()
  expect_true(all(c("ranger", "xgboost", "gbm", "glmnet", "svm", "nnet", "gam",
                    "rpart", "knn", "lm", "glm", "randomForest") %in% lt$learner))
  expect_true(all(c("installed", "regression", "classification") %in% names(lt)))
  expect_error(spat_ml(log(zinc) ~ elev, ms, "nope", folds = fo), "unknown algorithm")
  expect_error(spat_ml(high ~ elev, ms, "lm", folds = fo), "classification")
})

reg_learners <- c(ranger = "ranger", randomForest = "randomForest", xgboost = "xgboost",
                  gbm = "gbm", glmnet = "glmnet", svm = "e1071", nnet = "nnet",
                  rpart = "rpart", knn = NA, lm = NA, glm = NA)

for (a in names(reg_learners)) {
  test_that(paste("regression learner works:", a), {
    if (!is.na(reg_learners[[a]])) skip_if_not_installed(reg_learners[[a]])
    args <- list(log(zinc) ~ elev + dist + om + ffreq, ms, a, folds = fo, seed = 1)
    if (a %in% c("ranger")) args$num.trees <- 100
    if (a %in% c("randomForest")) args$ntree <- 100
    m <- do.call(spat_ml, args)
    expect_equal(m$task, "regression")
    expect_false(anyNA(m$cv$predicted))
    expect_true(m$metrics[["R2"]] > 0.2)
    p <- predict(m, ms[1:3, ])
    expect_length(p, 3)
    expect_true(all(is.finite(p)))
  })
}

for (a in setdiff(names(reg_learners), "lm")) {
  test_that(paste("classification learner works:", a), {
    if (!is.na(reg_learners[[a]])) skip_if_not_installed(reg_learners[[a]])
    args <- list(high ~ elev + dist + ffreq, ms, a, folds = fo, seed = 1)
    if (a %in% c("ranger")) args$num.trees <- 100
    if (a %in% c("randomForest")) args$ntree <- 100
    m <- suppressWarnings(do.call(spat_ml, args))
    expect_equal(m$task, "classification")
    expect_true(all(m$cv$predicted >= 0 & m$cv$predicted <= 1))
    expect_true(m$metrics[["AUC"]] > 0.7)
    cl <- predict(m, ms[1:4, ], type = "class")
    expect_s3_class(cl, "factor")
    expect_equal(levels(cl), c("no", "yes"))
  })
}

test_that("generalised additive models accept smooth terms", {
  skip_if_not_installed("mgcv")
  m <- spat_ml(log(zinc) ~ s(elev) + s(dist) + ffreq, ms, "gam", folds = fo)
  expect_true(m$metrics[["R2"]] > 0.3)
})

test_that("classification metrics and positive class", {
  ev <- spat_evaluate(observed = c(0, 0, 1, 1), predicted = c(0.1, 0.4, 0.35, 0.8),
                      task = "classification")
  expect_equal(ev[["AUC"]], 0.75)
  expect_equal(ev[["Brier"]], mean(c(0.1, 0.4, 0.65, 0.2)^2))
  m <- spat_ml(high ~ elev + dist, ms, "glm", folds = fo, positive = "no")
  expect_equal(m$classes, c("yes", "no"))
  expect_s3_class(plot(m), "ggplot")
})

test_that("environmental blocking", {
  fe <- spat_folds(ms, k = 4, method = "environmental",
                   covariates = c("elev", "dist", "soil"), seed = 1)
  expect_equal(length(unique(fe)), 4)
  m <- spat_ml(log(zinc) ~ elev + dist, ms, "lm", validation = "environmental",
               k = 4, seed = 1)
  expect_equal(m$validation, "environmental")
  expect_error(spat_folds(ms, method = "environmental"), "covariates")
})
