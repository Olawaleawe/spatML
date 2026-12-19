.fit_learner <- function(learner, formula, data) {
  do.call(learner$fit, c(list(formula = formula, data = data), learner$args))
}

.predictor_vars <- function(formula, data) {
  tt <- terms(formula, data = data)
  rhs <- all.vars(stats::delete.response(tt))
  intersect(rhs, names(data))
}

.response_vars <- function(formula) all.vars(formula[[2]])

.default_metrics <- function(task) {
  if (task == "classification") c("AUC", "Brier", "logloss", "accuracy")
  else c("RMSE", "MAE", "R2", "bias")
}

.loss_metric <- function(task) if (task == "classification") "Brier" else "RMSE"

#' Spatial machine learning with spatial cross-validation
#'
#' Fits a predictive model and estimates its performance with spatially
#' structured cross-validation in one call, through a common interface to
#' twelve learners (see \code{\link{spat_learners}}) or any user-defined
#' learner. Regression and binary classification are supported.
#'
#' @param formula Model formula, e.g. \code{log(zinc) ~ elev + dist + om}.
#'   A numeric response gives regression; a factor, character or logical
#'   response with two classes gives binary classification.
#' @param data An \code{sf} object (required for spatial validation) or a
#'   data frame (with user-supplied \code{folds}).
#' @param algorithm One of the learners listed by \code{spat_learners()}:
#'   \code{"ranger"} (alias \code{"rf"}), \code{"randomForest"},
#'   \code{"xgboost"}, \code{"gbm"} (alias \code{"boosting"}),
#'   \code{"glmnet"}, \code{"svm"}, \code{"nnet"}, \code{"gam"},
#'   \code{"rpart"}, \code{"knn"}, \code{"lm"}, \code{"glm"}; or a custom
#'   learner: a list with \code{fit = function(formula, data, ...)} and
#'   \code{predict = function(object, newdata)} returning numeric
#'   predictions (probabilities of the positive class for classification),
#'   and optionally \code{label}.
#' @param validation \code{"block"}, \code{"cluster"}, \code{"environmental"},
#'   \code{"random"}, \code{"buffer_loo"} (leave one observation out,
#'   excluding training observations within \code{buffer}) or \code{"none"}.
#' @param k Number of folds.
#' @param folds Optional precomputed fold vector (e.g. from
#'   \code{\link{spat_folds}}); overrides \code{validation}.
#' @param buffer Distance; training observations closer than this to any
#'   test observation are excluded in each fold (spatial buffering).
#' @param block_size Block size for \code{validation = "block"}.
#' @param positive For classification, the class treated as the event
#'   (default: the second factor level).
#' @param seed Optional random seed for folds and learners.
#' @param ... Further arguments passed to the learner (e.g.
#'   \code{num.trees} for \pkg{ranger}, \code{nrounds} and \code{eta} for
#'   \pkg{xgboost}, \code{alpha} for \pkg{glmnet}, \code{size} for
#'   \pkg{nnet}, \code{k} for \code{"knn"}).
#' @return An object of class \code{spat_ml} containing the final model
#'   fitted to all data (\code{model}), cross-validated predictions
#'   (\code{cv}), overall and per-fold metrics, the folds, the task and the
#'   data.
#' @seealso \code{\link{spat_learners}}, \code{\link{spat_evaluate}},
#'   \code{\link{spat_compare}}, \code{\link{spat_explain}},
#'   \code{\link{spat_audit}}
#' @examples
#' m_lm <- spat_ml(log(zinc) ~ elev + sqrt(dist) + ffreq, meuse_soil,
#'                 algorithm = "lm", validation = "block", seed = 1)
#' m_lm
#'
#' # Binary classification: is zinc above the 500 ppm intervention level?
#' meuse_soil$high_zinc <- factor(meuse_soil$zinc > 500, labels = c("no", "yes"))
#' m_cls <- spat_ml(high_zinc ~ elev + dist + ffreq, meuse_soil, "glm",
#'                  validation = "cluster", seed = 1)
#' m_cls$metrics
#' \donttest{
#' if (requireNamespace("ranger", quietly = TRUE)) {
#'   m_rf <- spat_ml(log(zinc) ~ elev + dist + om + ffreq + soil,
#'                   meuse_soil[!is.na(meuse_soil$om), ],
#'                   algorithm = "ranger", validation = "cluster", k = 5,
#'                   seed = 1, num.trees = 300)
#'   plot(m_rf)
#' }
#' }
#' @export
spat_ml <- function(formula, data, algorithm = "ranger",
                    validation = c("block", "cluster", "environmental", "random",
                                   "buffer_loo", "none"),
                    k = 5, folds = NULL, buffer = 0, block_size = NULL,
                    positive = NULL, seed = NULL, ...) {
  validation <- match.arg(validation)
  cl <- match.call()
  df <- .drop_geom(data)
  resp_name <- .response_vars(formula)
  vars <- unique(c(resp_name, .predictor_vars(formula, df)))
  miss <- !stats::complete.cases(df[, intersect(vars, names(df)), drop = FALSE])
  if (any(miss)) {
    warning(sum(miss), " rows with missing values in model variables were removed.",
            call. = FALSE)
    data <- data[!miss, ]
    df <- df[!miss, , drop = FALSE]
  }
  n <- nrow(df)
  resp <- eval(formula[[2]], df, environment(formula))
  classes <- NULL
  if (is.numeric(resp)) {
    task <- "regression"
    y <- as.numeric(resp)
  } else {
    task <- "classification"
    f <- as.factor(resp)
    if (nlevels(f) != 2) {
      stop("classification requires exactly two classes; found ", nlevels(f), ".",
           call. = FALSE)
    }
    positive <- positive %||% levels(f)[2]
    if (!positive %in% levels(f)) stop("'positive' is not a class of the response.",
                                       call. = FALSE)
    classes <- c(setdiff(levels(f), positive), positive)
    if (length(resp_name) == 1 && resp_name %in% names(df)) {
      df[[resp_name]] <- factor(as.character(f), levels = classes)
      if (inherits(data, "sf")) data[[resp_name]] <- df[[resp_name]]
    }
    y <- as.integer(f == positive)
  }
  learner <- .make_learner(algorithm, task = task, ...)
  has_geom <- inherits(data, "sf")
  .set_seed(seed)
  if (!is.null(folds)) {
    if (length(folds) != n) stop("'folds' must have one entry per row.", call. = FALSE)
    validation <- attr(folds, "method") %||% "user"
  } else if (validation == "none") {
    folds <- NULL
  } else if (validation == "buffer_loo") {
    folds <- seq_len(n)
  } else {
    if (!has_geom && validation %in% c("block", "cluster")) {
      stop("spatial validation requires an sf object; supply 'folds' otherwise.",
           call. = FALSE)
    }
    pred_names <- .predictor_vars(formula, df)
    xin <- if (has_geom) data else cbind(x = seq_len(n), y = 0)
    folds <- spat_folds(xin, k = k, method = validation, block_size = block_size,
                        covariates = if (validation == "environmental")
                          df[, pred_names, drop = FALSE] else NULL)
  }
  if (buffer > 0 && !has_geom) stop("'buffer' requires an sf object.", call. = FALSE)
  cc <- if (has_geom) .coords(data) else NULL
  longlat <- has_geom && .is_longlat(data)
  cvpred <- rep(NA_real_, n)
  ntrain <- integer(0)
  if (!is.null(folds)) {
    for (f in sort(unique(folds))) {
      te <- which(folds == f)
      tr <- which(folds != f)
      if (buffer > 0) {
        dmin <- apply(.dist_matrix(cc[tr, , drop = FALSE], cc[te, , drop = FALSE],
                                   longlat), 1, min)
        tr <- tr[dmin > buffer]
      }
      if (length(tr) < 3) stop("too few training observations in fold ", f,
                               "; reduce 'buffer'.", call. = FALSE)
      if (task == "classification" && length(unique(y[tr])) < 2) {
        stop("fold ", f, " leaves only one class for training; use fewer folds.",
             call. = FALSE)
      }
      fit <- .fit_learner(learner, formula, df[tr, , drop = FALSE])
      cvpred[te] <- learner$predict(fit, df[te, , drop = FALSE])
      ntrain <- c(ntrain, length(tr))
    }
  }
  model <- .fit_learner(learner, formula, df)
  cv <- data.frame(observed = y, predicted = cvpred,
                   fold = if (is.null(folds)) NA_integer_ else as.integer(folds))
  if (is.null(folds)) cv$predicted <- learner$predict(model, df)
  metrics <- spat_evaluate(observed = cv$observed, predicted = cv$predicted,
                           task = task)
  fold_metrics <- if (!is.null(folds) && validation != "buffer_loo") {
    do.call(rbind, lapply(split(cv, cv$fold), function(d) {
      data.frame(fold = d$fold[1], n = nrow(d),
                 t(spat_evaluate(observed = d$observed, predicted = d$predicted,
                                 task = task,
                                 metrics = if (task == "regression")
                                   c("RMSE", "MAE", "bias") else c("Brier", "accuracy"))))
    }))
  } else NULL
  structure(list(call = cl, formula = formula, algorithm = learner$label,
                 learner = learner, task = task, classes = classes,
                 validation = validation, k = length(unique(folds)),
                 buffer = buffer, folds = folds, cv = cv, metrics = metrics,
                 fold_metrics = fold_metrics, model = model, data = data,
                 response = resp_name, predictors = .predictor_vars(formula, df), n = n,
                 mean_train_size = if (length(ntrain)) mean(ntrain) else n,
                 seed = seed),
            class = "spat_ml")
}

#' @export
print.spat_ml <- function(x, ...) {
  cat("<spatML model>\n")
  cat(sprintf("  Formula     : %s\n", paste(deparse(x$formula), collapse = " ")))
  cat(sprintf("  Algorithm   : %s\n", x$algorithm))
  cat(sprintf("  Task        : %s%s\n", x$task,
              if (x$task == "classification")
                sprintf(" (event = '%s')", x$classes[2]) else ""))
  cat(sprintf("  Observations: %d\n", x$n))
  if (x$validation == "none") {
    cat("  Validation  : none (metrics are in-sample)\n")
  } else {
    cat(sprintf("  Validation  : %s, %d folds%s\n", x$validation, x$k,
                if (x$buffer > 0) sprintf(", buffer %s", .fmt(x$buffer)) else ""))
  }
  cat("  Cross-validated performance:\n")
  m <- x$metrics
  cat(sprintf("    %-11s %s\n", names(m), formatC(m, digits = 4, format = "f")), sep = "")
  invisible(x)
}

#' @export
summary.spat_ml <- function(object, ...) {
  print(object)
  if (!is.null(object$fold_metrics)) {
    cat("  Per-fold metrics:\n")
    fm <- object$fold_metrics
    fm[-(1:2)] <- lapply(fm[-(1:2)], round, 4)
    print(fm, row.names = FALSE)
  }
  invisible(object)
}

#' @rdname spatML-plots
#' @export
plot.spat_ml <- function(x, ...) {
  d <- x$cv
  if (x$task == "classification") {
    d$class <- factor(d$observed, levels = c(0, 1), labels = x$classes)
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$predicted, fill = .data$class)) +
      ggplot2::geom_histogram(bins = 25, alpha = 0.7, position = "identity",
                              colour = "white") +
      ggplot2::scale_fill_manual(values = c("#2C7BB6", "#D7191C"), name = "Observed") +
      ggplot2::labs(title = "Cross-validated predicted probabilities",
                    subtitle = sprintf("%s, %s validation: AUC = %.3f, Brier = %.3f",
                                       x$algorithm, x$validation, x$metrics[["AUC"]],
                                       x$metrics[["Brier"]]),
                    x = sprintf("P(%s)", x$classes[2]), y = "Count") +
      .theme_spat())
  }
  lim <- range(c(d$observed, d$predicted), na.rm = TRUE)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$predicted, y = .data$observed)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
    ggplot2::geom_point(alpha = 0.7, colour = "#2C7BB6") +
    ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(title = "Observed versus cross-validated predictions",
                  subtitle = sprintf("%s, %s validation: RMSE = %.3f, R2 = %.3f",
                                     x$algorithm, x$validation, x$metrics[["RMSE"]],
                                     x$metrics[["R2"]]),
                  x = "Predicted", y = "Observed") +
    .theme_spat()
}

#' Predict from a spatial machine learning model
#'
#' @param object A \code{spat_ml} object.
#' @param newdata An \code{sf} object or data frame with the predictors.
#'   If missing, fitted values for the training data are returned.
#' @param interval \code{"none"}, \code{"conformal"} (distribution-free
#'   intervals from spatially cross-validated residuals, see
#'   \code{\link{spat_conformal}}) or \code{"quantile"} (requires a
#'   \pkg{ranger} model fitted with \code{quantreg = TRUE}).
#' @param level Coverage of the prediction interval.
#' @param type For classification, \code{"prob"} (probability of the event
#'   class) or \code{"class"}.
#' @param threshold Probability threshold for \code{type = "class"}.
#' @param ... Passed to \code{\link{spat_conformal}}.
#' @return A numeric vector of predictions (or a factor of classes), or a
#'   data frame with \code{fit}, \code{lwr} and \code{upr} for intervals.
#' @examples
#' m <- spat_ml(log(zinc) ~ sqrt(dist) + ffreq, meuse_soil, algorithm = "lm",
#'              validation = "block", seed = 1)
#' predict(m, meuse_grid[1:5, ])
#' predict(m, meuse_grid[1:5, ], interval = "conformal")
#' @export
predict.spat_ml <- function(object, newdata, interval = c("none", "conformal", "quantile"),
                            level = 0.9, type = c("prob", "class"), threshold = 0.5, ...) {
  interval <- match.arg(interval)
  type <- match.arg(type)
  if (missing(newdata)) newdata <- object$data
  nd <- .drop_geom(newdata)
  fit <- object$learner$predict(object$model, nd)
  if (object$task == "classification") {
    if (interval != "none") stop("intervals are available for regression only.", call. = FALSE)
    if (type == "class") {
      return(factor(ifelse(fit >= threshold, object$classes[2], object$classes[1]),
                    levels = object$classes))
    }
    return(fit)
  }
  if (interval == "none") return(fit)
  if (interval == "conformal") {
    return(spat_conformal(object, newdata = newdata, level = level, ...))
  }
  if (!inherits(object$model, "ranger") || is.null(object$model$random.node.values)) {
    stop("quantile intervals require algorithm = 'ranger' with quantreg = TRUE.",
         call. = FALSE)
  }
  a <- (1 - level) / 2
  q <- stats::predict(object$model, data = nd, type = "quantiles",
                      quantiles = c(a, 1 - a), num.threads = 1)$predictions
  data.frame(fit = fit, lwr = q[, 1], upr = q[, 2])
}

.auc <- function(y, p) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(p)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Predictive performance metrics
#'
#' @param object Optional \code{spat_ml} object; its cross-validated
#'   predictions are evaluated.
#' @param observed,predicted Numeric vectors (used when \code{object} is
#'   \code{NULL}). For classification, \code{observed} is 0/1 and
#'   \code{predicted} the probability of class 1.
#' @param task \code{"regression"} or \code{"classification"}.
#' @param metrics Metrics to return. Regression: \code{"RMSE"},
#'   \code{"MAE"}, \code{"R2"} (model efficiency, \eqn{1 - SSE/SST}),
#'   \code{"bias"} (mean of predicted minus observed), \code{"r"} (Pearson
#'   correlation), \code{"CCC"} (Lin's concordance correlation).
#'   Classification: \code{"AUC"}, \code{"Brier"}, \code{"logloss"},
#'   \code{"accuracy"}, \code{"sensitivity"}, \code{"specificity"},
#'   \code{"bias"} (mean predicted probability minus observed event rate).
#' @param threshold Classification threshold for accuracy, sensitivity
#'   and specificity.
#' @return A named numeric vector.
#' @examples
#' spat_evaluate(observed = c(1, 2, 3, 4), predicted = c(1.1, 1.9, 3.2, 3.7))
#' spat_evaluate(observed = c(0, 0, 1, 1), predicted = c(0.1, 0.6, 0.4, 0.9),
#'               task = "classification")
#' @export
spat_evaluate <- function(object = NULL, observed = NULL, predicted = NULL,
                          task = NULL, metrics = NULL, threshold = 0.5) {
  if (!is.null(object)) {
    if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
    observed <- object$cv$observed; predicted <- object$cv$predicted
    task <- object$task
  }
  task <- task %||% "regression"
  task <- match.arg(task, c("regression", "classification"))
  metrics <- metrics %||% c(.default_metrics(task),
                            if (task == "regression") c("r", "CCC")
                            else c("sensitivity", "specificity"))
  ok <- !is.na(observed) & !is.na(predicted)
  o <- observed[ok]; p <- predicted[ok]
  if (task == "classification") {
    pc <- pmin(pmax(p, 1e-15), 1 - 1e-15)
    cls <- as.integer(p >= threshold)
    vals <- c(AUC = .auc(o, p), Brier = mean((p - o)^2),
              logloss = -mean(o * log(pc) + (1 - o) * log(1 - pc)),
              accuracy = mean(cls == o),
              sensitivity = if (any(o == 1)) mean(cls[o == 1] == 1) else NA_real_,
              specificity = if (any(o == 0)) mean(cls[o == 0] == 0) else NA_real_,
              bias = mean(p) - mean(o))
  } else {
    e <- p - o
    vals <- c(
      RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)),
      R2 = 1 - sum(e^2) / sum((o - mean(o))^2), bias = mean(e),
      r = if (length(o) > 2 && sd(p) > 0) cor(o, p) else NA_real_,
      CCC = {
        so <- mean((o - mean(o))^2); sp <- mean((p - mean(p))^2)
        2 * mean((o - mean(o)) * (p - mean(p))) / (so + sp + (mean(o) - mean(p))^2)
      })
  }
  vals[intersect(metrics, names(vals))]
}

#' Compare models and validation strategies
#'
#' Tabulates cross-validated metrics of several \code{spat_ml} fits side by
#' side. Comparing random and spatial validation of the same model reveals
#' how optimistic random cross-validation is under spatial
#' autocorrelation; comparing learners under the same spatial folds gives a
#' fair benchmark.
#'
#' @param ... \code{spat_ml} objects, optionally named, or a single list of
#'   them.
#' @param metrics Metrics to report (see \code{\link{spat_evaluate}});
#'   defaults depend on the task.
#' @return A data frame of class \code{spat_compare}.
#' @examples
#' f <- log(zinc) ~ elev + sqrt(dist)
#' cmp <- spat_compare(
#'   random = spat_ml(f, meuse_soil, "lm", validation = "random", seed = 1),
#'   block  = spat_ml(f, meuse_soil, "lm", validation = "block", seed = 1))
#' cmp
#' @export
spat_compare <- function(..., metrics = NULL) {
  mods <- list(...)
  if (length(mods) == 1 && is.list(mods[[1]]) && !inherits(mods[[1]], "spat_ml")) {
    mods <- mods[[1]]
  }
  if (!all(vapply(mods, inherits, logical(1), "spat_ml"))) {
    stop("all inputs must be 'spat_ml' objects.", call. = FALSE)
  }
  tasks <- unique(vapply(mods, function(m) m$task, character(1)))
  if (length(tasks) > 1) stop("all models must share the same task.", call. = FALSE)
  metrics <- metrics %||% .default_metrics(tasks)
  nm <- names(mods)
  if (is.null(nm)) nm <- rep("", length(mods))
  nm[nm == ""] <- vapply(mods[nm == ""], function(m)
    paste(m$algorithm, m$validation, sep = "/"), character(1))
  out <- do.call(rbind, lapply(seq_along(mods), function(i) {
    m <- mods[[i]]
    data.frame(model = nm[i], algorithm = m$algorithm, validation = m$validation,
               t(spat_evaluate(m, metrics = metrics)))
  }))
  class(out) <- c("spat_compare", "data.frame")
  out
}

#' @export
print.spat_compare <- function(x, digits = 4, ...) {
  cat("<spatML model comparison>\n")
  y <- as.data.frame(unclass(x))
  num <- vapply(y, is.numeric, logical(1))
  y[num] <- lapply(y[num], round, digits)
  print(y, row.names = FALSE)
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_compare <- function(x, metric = NULL, ...) {
  y <- as.data.frame(unclass(x))
  metric <- metric %||% names(y)[4]
  if (!metric %in% names(y)) stop("metric '", metric, "' not in the comparison.", call. = FALSE)
  y$model <- factor(y$model, levels = y$model)
  ggplot2::ggplot(y, ggplot2::aes(x = .data$model, y = .data[[metric]],
                                  fill = .data$validation)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::scale_fill_viridis_d(name = "Validation", end = 0.85) +
    ggplot2::labs(title = sprintf("Cross-validated %s by model", metric),
                  x = NULL, y = metric) +
    .theme_spat() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}
