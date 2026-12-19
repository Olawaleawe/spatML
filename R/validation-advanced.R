.wquantile <- function(s, w, level) {
  o <- order(s); s <- s[o]; w <- w[o]
  cw <- cumsum(w)
  i <- which(cw >= level)[1]
  if (is.na(i)) Inf else s[i]
}

#' Spatially weighted conformal prediction intervals
#'
#' Distribution-free prediction intervals for any regression learner, built
#' from the absolute residuals of spatial cross-validation (which are honest
#' out-of-area errors). With \code{method = "global"} one interval width is
#' used everywhere (split conformal prediction). With \code{method =
#' "local"} the calibration residuals are weighted by their geographic
#' proximity to the prediction location (weighted conformal prediction,
#' Tibshirani et al. 2019), so intervals widen where the model is locally
#' less accurate.
#'
#' @param object A regression \code{spat_ml} object fitted with cross-
#'   validation.
#' @param newdata Locations to predict. If \code{NULL}, intervals are
#'   computed for the training observations in leave-one-out fashion (each
#'   observation's own residual is excluded) and empirical coverage is
#'   reported.
#' @param level Nominal coverage.
#' @param method \code{"local"} or \code{"global"}.
#' @param k Number of nearest calibration locations defining the adaptive
#'   Gaussian kernel bandwidth for \code{method = "local"}.
#' @param group Optional grouping (column name or vector) for coverage by
#'   group when \code{newdata} is \code{NULL}.
#' @return A data frame (an \code{sf} object if the input has geometry)
#'   with \code{fit}, \code{lwr}, \code{upr} and \code{width}; when
#'   \code{newdata} is \code{NULL} also \code{observed} and \code{covered},
#'   with attributes \code{coverage}, \code{mean_width} and (if
#'   \code{group} is given) \code{group_coverage}.
#' @references Tibshirani, R. J., Foygel Barber, R., Candes, E. and Ramdas,
#'   A. (2019). Conformal prediction under covariate shift. \emph{Advances in
#'   Neural Information Processing Systems}, 32. Lei, J., G'Sell, M.,
#'   Rinaldo, A., Tibshirani, R. J. and Wasserman, L. (2018).
#'   Distribution-free predictive inference for regression. \emph{Journal of
#'   the American Statistical Association}, 113, 1094-1111.
#' @examples
#' m <- spat_ml(log(zinc) ~ sqrt(dist) + elev, meuse_soil, "lm",
#'              validation = "block", seed = 1)
#' ci <- spat_conformal(m, level = 0.9)
#' attr(ci, "coverage")
#' head(spat_conformal(m, newdata = meuse_soil[1:5, ]))
#' @export
spat_conformal <- function(object, newdata = NULL, level = 0.9,
                           method = c("local", "global"), k = 50, group = NULL) {
  method <- match.arg(method)
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  if (object$task != "regression") stop("conformal intervals are for regression.", call. = FALSE)
  if (all(is.na(object$cv$fold))) {
    stop("the model has no cross-validation; refit with spatial validation.", call. = FALSE)
  }
  sc <- abs(object$cv$observed - object$cv$predicted)
  ncal <- length(sc)
  geo <- inherits(object$data, "sf")
  if (method == "local" && !geo) stop("local conformal intervals need sf data.", call. = FALSE)
  eval_mode <- is.null(newdata)
  target <- if (eval_mode) object$data else newdata
  fit <- if (eval_mode) object$cv$predicted else predict(object, target)
  m <- length(fit)
  q <- numeric(m)
  if (method == "global") {
    for (i in seq_len(m)) {
      s <- if (eval_mode) sc[-i] else sc
      nn <- length(s)
      q[i] <- .wquantile(s, rep(1 / (nn + 1), nn), level)
    }
  } else {
    D <- .dist_matrix(.coords(target), .coords(object$data), .is_longlat(object$data))
    kk <- min(k, ncal - eval_mode)
    for (i in seq_len(m)) {
      d <- D[i, ]
      s <- sc
      if (eval_mode) { d <- d[-i]; s <- s[-i] }
      h <- sort(d)[kk] + 1e-12
      w <- exp(-0.5 * (d / h)^2)
      q[i] <- .wquantile(s, w / (sum(w) + 1), level)
    }
  }
  out <- data.frame(fit = fit, lwr = fit - q, upr = fit + q, width = 2 * q)
  if (eval_mode) {
    out$observed <- object$cv$observed
    out$covered <- out$observed >= out$lwr & out$observed <= out$upr
  }
  res <- if (inherits(target, "sf")) sf::st_sf(out, geometry = sf::st_geometry(target)) else out
  if (eval_mode) {
    attr(res, "coverage") <- mean(out$covered)
    attr(res, "mean_width") <- mean(out$width[is.finite(out$width)])
    if (!is.null(group)) {
      g <- if (is.character(group) && length(group) == 1) as.character(object$data[[group]])
           else as.character(group)
      gc <- tapply(out$covered, g, mean)
      attr(res, "group_coverage") <- data.frame(group = names(gc), n = as.integer(table(g)[names(gc)]),
                                                coverage = as.numeric(gc), row.names = NULL)
    }
  }
  attr(res, "level") <- level
  attr(res, "method") <- method
  res
}

#' Area of applicability of a spatial prediction model
#'
#' Computes the dissimilarity index (DI) of new locations to the training
#' data in predictor space and delineates the area of applicability (AOA):
#' the region where the model can be expected to perform as well as in
#' cross-validation (Meyer and Pebesma 2021). Predictions outside the AOA
#' are extrapolations and should be reported with caution.
#'
#' @param object A \code{spat_ml} object.
#' @param newdata Prediction locations with the predictors.
#' @param weights Variable weights: \code{NULL} (equal), \code{"importance"}
#'   (permutation importance from \code{\link{spat_importance}}) or a named
#'   numeric vector by predictor.
#' @return An object of class \code{spat_aoa}: \code{newdata} (as given)
#'   with columns \code{DI} and \code{AOA}, plus the threshold, the
#'   training DI values and the share of new locations inside the AOA.
#' @details Predictors are expanded to a numeric design (factors as
#'   indicators), standardised with training means and standard deviations
#'   and weighted. The DI of a location is its distance to the nearest
#'   training point divided by the mean distance between training points.
#'   Training DI values are computed against training points in other
#'   cross-validation folds, and the threshold is their outlier-removed
#'   maximum (the upper whisker \eqn{Q_3 + 1.5\,IQR}, capped at the
#'   maximum).
#' @references Meyer, H. and Pebesma, E. (2021). Predicting into unknown
#'   space? Estimating the area of applicability of spatial prediction
#'   models. \emph{Methods in Ecology and Evolution}, 12, 1620-1633.
#' @examples
#' m <- spat_ml(log(zinc) ~ dist + ffreq + soil, meuse_soil, "lm",
#'              validation = "cluster", seed = 1)
#' aoa <- spat_aoa(m, meuse_grid)
#' aoa
#' plot(aoa)
#' @export
spat_aoa <- function(object, newdata, weights = NULL) {
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  vars <- object$predictors
  ftr <- stats::reformulate(vars)
  td <- .drop_geom(object$data)
  des <- .design_fit(ftr, td)
  Xt <- des$X
  Xn <- .design_new(des, .drop_geom(newdata))
  mu <- colMeans(Xt); s <- apply(Xt, 2, sd); s[s == 0] <- 1
  Xt <- scale(Xt, mu, s); Xn <- scale(Xn, mu, s)
  wv <- rep(1, ncol(Xt))
  if (!is.null(weights)) {
    if (identical(weights, "importance")) {
      imp <- spat_importance(object, nsim = 5)
      weights <- stats::setNames(pmax(imp$importance, 0), imp$variable)
    }
    asg <- attr(stats::model.matrix(des$terms, model.frame(des$terms, td)), "assign")
    asg <- asg[asg > 0]
    tl <- attr(des$terms, "term.labels")
    wv <- unname(weights[tl[asg]])
    wv[is.na(wv)] <- 0
    if (all(wv == 0)) wv <- rep(1, ncol(Xt))
  }
  Xt <- sweep(Xt, 2, wv, "*"); Xn <- sweep(Xn, 2, wv, "*")
  Dt <- sqrt(.dist_sq(Xt, Xt))
  dbar <- mean(Dt[upper.tri(Dt)])
  folds <- object$folds
  di_train <- vapply(seq_len(nrow(Xt)), function(i) {
    other <- if (is.null(folds)) setdiff(seq_len(nrow(Xt)), i) else which(folds != folds[i])
    min(Dt[i, other])
  }, numeric(1)) / dbar
  qs <- stats::quantile(di_train, c(0.25, 0.75))
  thr <- min(max(di_train), qs[[2]] + 1.5 * diff(qs))
  di <- numeric(nrow(Xn))
  for (s0 in split(seq_len(nrow(Xn)), ceiling(seq_len(nrow(Xn)) / 2000))) {
    di[s0] <- sqrt(apply(.dist_sq(Xn[s0, , drop = FALSE], Xt), 1, min)) / dbar
  }
  out <- newdata
  out$DI <- di
  out$AOA <- di <= thr
  structure(list(result = out, threshold = thr, train_DI = di_train,
                 share_inside = mean(out$AOA), weights = stats::setNames(wv, colnames(Xt))),
            class = "spat_aoa")
}

#' @export
print.spat_aoa <- function(x, ...) {
  cat("<spatML area of applicability>\n")
  cat(sprintf("  Prediction locations : %d\n", nrow(x$result)))
  cat(sprintf("  DI threshold         : %.4f\n", x$threshold))
  cat(sprintf("  Inside the AOA       : %.1f%%\n", 100 * x$share_inside))
  cat(sprintf("  DI range (new data)  : %.3f to %.3f\n", min(x$result$DI), max(x$result$DI)))
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_aoa <- function(x, type = c("aoa", "di"), ...) {
  type <- match.arg(type)
  r <- x$result
  if (!inherits(r, "sf")) stop("mapping requires sf newdata.", call. = FALSE)
  r$status <- factor(ifelse(r$AOA, "Inside AOA", "Outside AOA"),
                     levels = c("Inside AOA", "Outside AOA"))
  poly <- .is_polygonal(r)
  p <- ggplot2::ggplot(r)
  if (type == "aoa") {
    p <- if (poly) p + ggplot2::geom_sf(ggplot2::aes(fill = .data$status), colour = NA) +
      ggplot2::scale_fill_manual(values = c("#9ECAE1", "#CB181D"), name = NULL, drop = FALSE)
    else p + ggplot2::geom_sf(ggplot2::aes(colour = .data$status), size = 0.8) +
      ggplot2::scale_colour_manual(values = c("#9ECAE1", "#CB181D"), name = NULL, drop = FALSE)
  } else {
    p <- if (poly) p + ggplot2::geom_sf(ggplot2::aes(fill = .data$DI), colour = NA) +
      ggplot2::scale_fill_viridis_c(name = "DI", option = "magma")
    else p + ggplot2::geom_sf(ggplot2::aes(colour = .data$DI), size = 0.8) +
      ggplot2::scale_colour_viridis_c(name = "DI", option = "magma")
  }
  p + ggplot2::labs(title = if (type == "aoa") "Area of applicability" else "Dissimilarity index",
                    subtitle = sprintf("%.1f%% of locations inside; threshold DI = %.3f",
                                       100 * x$share_inside, x$threshold)) +
    .theme_spat()
}

#' Forward feature selection with spatial cross-validation
#'
#' Selects predictors by their contribution to spatially cross-validated
#' performance (Meyer et al. 2018): all pairs of candidate predictors are
#' evaluated first, then the remaining predictors are added one at a time
#' as long as the spatial cross-validation loss improves. Predictors that
#' only help a model interpolate between nearby training locations, such
#' as coordinates, tend to be dropped.
#'
#' @param formula Formula with the response and all candidate predictors.
#' @param data An \code{sf} object.
#' @param algorithm Learner (see \code{\link{spat_learners}}).
#' @param folds Fold vector; by default spatial cluster folds.
#' @param k Number of folds when \code{folds} is \code{NULL}.
#' @param metric Loss to minimise; defaults to RMSE (regression) or Brier
#'   score (classification).
#' @param seed Optional random seed.
#' @param ... Passed to the learner.
#' @return An object of class \code{spat_ffs} with the \code{selected}
#'   variables, the selection \code{history} and the final \code{model}.
#' @references Meyer, H., Reudenbach, C., Hengl, T., Katurji, M. and Nauss,
#'   T. (2018). Improving performance of spatio-temporal machine learning
#'   models using forward feature selection and target-oriented
#'   validation. \emph{Environmental Modelling and Software}, 101, 1-9.
#' @examples
#' sel <- spat_ffs(log(zinc) ~ elev + dist + ffreq + soil + x + y,
#'                 meuse_soil, algorithm = "lm", k = 5, seed = 1)
#' sel
#' @export
spat_ffs <- function(formula, data, algorithm = "lm", folds = NULL, k = 5,
                     metric = NULL, seed = NULL, ...) {
  .set_seed(seed)
  df <- .drop_geom(data)
  cand <- .predictor_vars(formula, df)
  if (length(cand) < 2) stop("at least two candidate predictors are needed.", call. = FALSE)
  resp <- paste(deparse(formula[[2]]), collapse = "")
  folds <- folds %||% spat_folds(data, k = k, method = "cluster")
  fitf <- function(v) {
    f <- stats::as.formula(paste(resp, "~", paste(v, collapse = " + ")),
                           env = environment(formula))
    m <- suppressWarnings(spat_ml(f, data, algorithm, folds = folds, ...))
    list(model = m, loss = spat_evaluate(m, metrics = metric %||% .loss_metric(m$task))[[1]])
  }
  pairs <- utils::combn(cand, 2, simplify = FALSE)
  hist <- list()
  best <- NULL; best_loss <- Inf
  for (pv in pairs) {
    r <- fitf(pv)
    hist[[length(hist) + 1]] <- data.frame(step = 1, variables = paste(pv, collapse = ", "),
                                           loss = r$loss, selected = FALSE)
    if (r$loss < best_loss) { best_loss <- r$loss; best <- pv; best_model <- r$model }
  }
  hist[[which.min(vapply(hist, function(h) h$loss, numeric(1)))]]$selected <- TRUE
  step <- 1
  repeat {
    rest <- setdiff(cand, best)
    if (!length(rest)) break
    step <- step + 1
    trial <- lapply(rest, function(v) fitf(c(best, v)))
    losses <- vapply(trial, function(t) t$loss, numeric(1))
    for (i in seq_along(rest)) {
      hist[[length(hist) + 1]] <- data.frame(step = step,
                                             variables = paste(c(best, rest[i]), collapse = ", "),
                                             loss = losses[i], selected = FALSE)
    }
    j <- which.min(losses)
    if (losses[j] >= best_loss) break
    best <- c(best, rest[j]); best_loss <- losses[j]; best_model <- trial[[j]]$model
    hist[[length(hist) - length(rest) + j]]$selected <- TRUE
  }
  structure(list(selected = best, dropped = setdiff(cand, best), loss = best_loss,
                 metric = metric %||% .loss_metric(best_model$task),
                 history = do.call(rbind, hist), model = best_model),
            class = "spat_ffs")
}

#' @export
print.spat_ffs <- function(x, ...) {
  cat("<spatML forward feature selection (spatial CV)>\n")
  cat(sprintf("  Selected : %s\n", paste(x$selected, collapse = ", ")))
  cat(sprintf("  Dropped  : %s\n", if (length(x$dropped)) paste(x$dropped, collapse = ", ")
              else "(none)"))
  cat(sprintf("  CV %s of selected model: %.4f\n", x$metric, x$loss))
  cat(sprintf("  Models evaluated: %d\n", nrow(x$history)))
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_ffs <- function(x, ...) {
  h <- x$history
  ggplot2::ggplot(h, ggplot2::aes(x = factor(.data$step), y = .data$loss)) +
    ggplot2::geom_jitter(ggplot2::aes(colour = .data$selected), width = 0.15, height = 0,
                         size = 2) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "#B2182B"),
                                 labels = c("Candidate", "Selected"), name = NULL) +
    ggplot2::labs(title = "Forward feature selection",
                  subtitle = paste("Selected:", paste(x$selected, collapse = ", ")),
                  x = "Step", y = sprintf("Spatial CV %s", x$metric)) +
    .theme_spat()
}

#' Integrated audit of a spatial model
#'
#' Runs a battery of checks that a spatial prediction model should pass
#' before its results are reported or used for decisions, and summarises
#' them in a scorecard: whether validation was spatial, predictive skill,
#' residual spatial autocorrelation, calibration, geographic fairness,
#' prediction interval coverage overall and by group, and the share of
#' prediction locations inside the area of applicability.
#'
#' @param object A \code{spat_ml} object.
#' @param group Optional grouping for fairness and coverage checks (as in
#'   \code{\link{spat_fairness}}).
#' @param group_col Label column when \code{group} is a polygon layer.
#' @param newdata Optional prediction locations for the area of
#'   applicability check.
#' @param level Nominal coverage of conformal intervals (regression).
#' @param nsim Permutations for the residual Moran test.
#' @param seed Optional random seed.
#' @return An object of class \code{spat_audit} with a \code{scorecard}
#'   data frame (check, value, criterion, status) and the component
#'   results.
#' @examples
#' m <- spat_ml(log(zinc) ~ sqrt(dist) + ffreq + soil, meuse_soil, "lm",
#'              validation = "block", seed = 1)
#' spat_audit(m, group = "soil", newdata = meuse_grid, nsim = 99, seed = 1)
#' @export
spat_audit <- function(object, group = NULL, group_col = NULL, newdata = NULL,
                       level = 0.9, nsim = 199, seed = NULL) {
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  rows <- list()
  add <- function(check, value, criterion, pass) {
    rows[[length(rows) + 1]] <<- data.frame(check = check, value = value, criterion = criterion,
                                            status = if (is.na(pass)) "INFO" else if (pass) "PASS" else "FLAG")
  }
  spatial_val <- object$validation %in% c("block", "cluster", "environmental", "buffer_loo")
  add("Validation design", object$validation, "spatial (block/cluster/environmental/buffered)",
      spatial_val)
  if (object$task == "regression") {
    add("Predictive skill (CV R2)", sprintf("%.3f", object$metrics[["R2"]]), "> 0", object$metrics[["R2"]] > 0)
  } else {
    add("Discrimination (CV AUC)", sprintf("%.3f", object$metrics[["AUC"]]), ">= 0.7",
        object$metrics[["AUC"]] >= 0.7)
  }
  dg <- spat_diagnostics(object, nsim = nsim, seed = seed)
  if (!is.null(dg$moran)) {
    add("Residual spatial autocorrelation", sprintf("I = %.3f, p = %s", dg$moran$I,
                                                    format.pval(dg$moran$p_value, digits = 2)),
        "p >= 0.05", dg$moran$p_value >= 0.05)
  }
  if (object$task == "regression") {
    sl <- dg$calibration[["slope"]]
  } else {
    pc <- pmin(pmax(object$cv$predicted, 1e-6), 1 - 1e-6)
    sl <- coef(stats::glm(object$cv$observed ~ stats::qlogis(pc), family = stats::binomial()))[[2]]
  }
  add("Calibration slope", sprintf("%.3f", sl), "0.8 to 1.2", sl >= 0.8 && sl <= 1.2)
  fa <- NULL
  if (!is.null(group)) {
    fa <- spat_fairness(object, group, group_col = group_col)
    add(sprintf("Fairness: %s ratio across groups", fa$loss),
        sprintf("%.2f", fa$disparity[["loss_ratio"]]), "<= 1.5",
        fa$disparity[["loss_ratio"]] <= 1.5)
    if (!is.null(fa$tests)) {
      add("Fairness: error differences (Kruskal-Wallis)",
          sprintf("p = %s", format.pval(fa$tests$abs_error$p.value, digits = 2)), "p >= 0.05",
          fa$tests$abs_error$p.value >= 0.05)
    }
  }
  cf <- NULL
  if (object$task == "regression" && !all(is.na(object$cv$fold)) && inherits(object$data, "sf")) {
    gvec <- NULL
    if (!is.null(group) && !inherits(group, "sf")) gvec <- group
    cf <- spat_conformal(object, level = level, group = gvec)
    add("Conformal interval coverage", sprintf("%.3f", attr(cf, "coverage")),
        sprintf("within 0.05 of %.2f", level), abs(attr(cf, "coverage") - level) <= 0.05)
    gcov <- attr(cf, "group_coverage")
    if (!is.null(gcov)) {
      ok <- gcov$n >= 5
      add("Coverage: worst group", sprintf("%.3f (%s)", min(gcov$coverage[ok]),
                                          gcov$group[ok][which.min(gcov$coverage[ok])]),
          sprintf(">= %.2f", level - 0.1), min(gcov$coverage[ok]) >= level - 0.1)
    }
  }
  aoa <- NULL
  if (!is.null(newdata)) {
    aoa <- spat_aoa(object, newdata)
    add("Area of applicability", sprintf("%.1f%% inside", 100 * aoa$share_inside), ">= 90%",
        aoa$share_inside >= 0.9)
  }
  sc <- do.call(rbind, rows)
  structure(list(scorecard = sc, diagnostics = dg, fairness = fa, conformal = cf, aoa = aoa,
                 n_flags = sum(sc$status == "FLAG")),
            class = "spat_audit")
}

#' @export
print.spat_audit <- function(x, ...) {
  cat("<spatML integrated model audit>\n")
  sc <- x$scorecard
  w1 <- max(nchar(sc$check)); w2 <- max(nchar(sc$value))
  cat(sprintf("  %-6s %-*s %-*s %s\n", "Status", w1, "Check", w2, "Value", "Criterion"))
  for (i in seq_len(nrow(sc))) {
    cat(sprintf("  %-6s %-*s %-*s %s\n", sc$status[i], w1, sc$check[i], w2, sc$value[i],
                sc$criterion[i]))
  }
  cat(sprintf("\n  %d check(s) flagged.\n", x$n_flags))
  invisible(x)
}
