#' Geographic fairness audit of predictive performance
#'
#' Evaluates whether a model performs equally well across regions or
#' population subgroups, using its cross-validated predictions. Large
#' disparities in error or systematic regional bias mean that decisions
#' based on the model would be less reliable for some places than others.
#'
#' @param object A \code{spat_ml} object.
#' @param group The grouping: the name of a column in the model data, a
#'   vector with one value per observation, or an \code{sf} polygon layer
#'   of regions (joined spatially to the observations).
#' @param group_col When \code{group} is a polygon layer, the column of
#'   region labels.
#' @param min_n Groups with fewer observations are reported but excluded
#'   from the disparity summary.
#' @return An object of class \code{spat_fairness} with a per-group table
#'   (regression: \code{n}, \code{RMSE}, \code{MAE}, \code{bias},
#'   \code{R2}; classification: \code{n}, \code{AUC}, \code{Brier},
#'   \code{accuracy}, \code{sensitivity}, \code{specificity}, \code{bias}),
#'   disparity measures (ratio and gap of the main loss, bias range) and Kruskal-Wallis tests of
#'   differences in signed and absolute errors between groups.
#' @examples
#' m <- spat_ml(log(zinc) ~ elev + sqrt(dist), meuse_soil, "lm",
#'              validation = "block", seed = 1)
#' fa <- spat_fairness(m, group = "soil")
#' fa
#' plot(fa)
#' @export
spat_fairness <- function(object, group, group_col = NULL, min_n = 5) {
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  n <- object$n
  if (inherits(group, "sf")) {
    if (is.null(group_col)) stop("'group_col' is required for a polygon layer.", call. = FALSE)
    if (!inherits(object$data, "sf")) stop("model data have no geometry.", call. = FALSE)
    reg <- sf::st_transform(group[, group_col], sf::st_crs(object$data))
    hit <- sf::st_intersects(object$data, reg)
    g <- vapply(hit, function(h) if (length(h)) as.character(reg[[group_col]][h[1]])
                else NA_character_, character(1))
  } else if (is.character(group) && length(group) == 1L) {
    if (!group %in% names(object$data)) stop("column '", group, "' not found.", call. = FALSE)
    g <- as.character(object$data[[group]])
  } else {
    if (length(group) != n) stop("'group' must have one value per observation.", call. = FALSE)
    g <- as.character(group)
  }
  cv <- object$cv
  cv$group <- g
  cv <- cv[!is.na(cv$group) & !is.na(cv$predicted), ]
  cv$error <- cv$predicted - cv$observed
  task <- object$task
  mets <- if (task == "regression") c("RMSE", "MAE", "bias", "R2") else
    c("AUC", "Brier", "accuracy", "sensitivity", "specificity", "bias")
  loss <- .loss_metric(task)
  tab <- do.call(rbind, lapply(split(cv, cv$group), function(d) {
    data.frame(group = d$group[1], n = nrow(d),
               t(spat_evaluate(observed = d$observed, predicted = d$predicted,
                               task = task, metrics = mets)))
  }))
  row.names(tab) <- NULL
  ok <- tab$n >= min_n
  disp <- if (sum(ok) >= 2) {
    c(loss_ratio = max(tab[[loss]][ok]) / min(tab[[loss]][ok]),
      loss_gap = max(tab[[loss]][ok]) - min(tab[[loss]][ok]),
      bias_range = max(tab$bias[ok]) - min(tab$bias[ok]))
  } else c(loss_ratio = NA_real_, loss_gap = NA_real_, bias_range = NA_real_)
  keep <- cv$group %in% tab$group[ok]
  kt <- if (length(unique(cv$group[keep])) >= 2) {
    list(bias = kruskal.test(cv$error[keep], factor(cv$group[keep])),
         abs_error = kruskal.test(abs(cv$error[keep]), factor(cv$group[keep])))
  } else NULL
  structure(list(table = tab, disparity = disp, tests = kt, loss = loss, task = task,
                 overall = object$metrics, min_n = min_n),
            class = "spat_fairness")
}

#' @export
print.spat_fairness <- function(x, ...) {
  cat("<spatML geographic fairness audit>\n")
  t <- x$table
  t[-(1:2)] <- lapply(t[-(1:2)], round, 4)
  print(t, row.names = FALSE)
  cat(sprintf("\n  Overall %-10s: %.4f\n", x$loss, x$overall[[x$loss]]))
  cat(sprintf("  %s ratio (max/min): %.3f   %s gap: %.4f\n", x$loss,
              x$disparity[["loss_ratio"]], x$loss, x$disparity[["loss_gap"]]))
  cat(sprintf("  Bias range        : %.4f\n", x$disparity[["bias_range"]]))
  if (!is.null(x$tests)) {
    cat(sprintf("  Kruskal-Wallis, signed errors  : p = %s\n",
                format.pval(x$tests$bias$p.value, digits = 3)))
    cat(sprintf("  Kruskal-Wallis, absolute errors: p = %s\n",
                format.pval(x$tests$abs_error$p.value, digits = 3)))
  }
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_fairness <- function(x, metric = NULL, ...) {
  metric <- metric %||% x$loss
  d <- x$table
  if (!metric %in% names(d)) stop("metric '", metric, "' not in the audit.", call. = FALSE)
  d$group <- factor(d$group, levels = d$group[order(d[[metric]])])
  ref <- if (metric == "bias") 0 else if (metric %in% names(x$overall))
    x$overall[[metric]] else mean(d[[metric]])
  ggplot2::ggplot(d, ggplot2::aes(x = .data[[metric]], y = .data$group)) +
    ggplot2::geom_vline(xintercept = ref, linetype = 2, colour = "grey40") +
    ggplot2::geom_segment(ggplot2::aes(x = ref, xend = .data[[metric]],
                                       yend = .data$group), colour = "grey70") +
    ggplot2::geom_point(ggplot2::aes(size = .data$n), colour = "#B2182B") +
    ggplot2::scale_size_continuous(name = "n", range = c(2, 6)) +
    ggplot2::labs(title = sprintf("Cross-validated %s by group", metric),
                  subtitle = if (metric == "bias") "Dashed line: no bias"
                  else "Dashed line: overall value", x = metric, y = NULL) +
    .theme_spat()
}

#' Spatial diagnostics of model residuals
#'
#' Tests cross-validated residuals for remaining spatial autocorrelation
#' (Moran's I), which signals spatial structure the model has not
#' captured, and assesses calibration by regressing observed on predicted
#' values (ideal intercept 0 and slope 1).
#'
#' @param object A \code{spat_ml} object.
#' @param w Optional \code{spat_weights}; by default six nearest neighbours
#'   (points) or queen contiguity (polygons).
#' @param nsim Permutations for the Moran test.
#' @param seed Optional random seed.
#' @return An object of class \code{spat_diagnostics} with residuals,
#'   Moran's I test, calibration intercept and slope, and metrics.
#' @examples
#' m <- spat_ml(log(zinc) ~ elev, meuse_soil, "lm", validation = "block",
#'              seed = 1)
#' dg <- spat_diagnostics(m, nsim = 99, seed = 1)
#' dg
#' plot(dg)
#' @export
spat_diagnostics <- function(object, w = NULL, nsim = 499, seed = NULL) {
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  cv <- object$cv
  res <- cv$observed - cv$predicted
  mt <- NULL
  if (inherits(object$data, "sf") || !is.null(w)) {
    w <- .as_weights(w, object$data)
    mt <- spat_moran(res, w, nsim = nsim, seed = seed)
    mt$var <- "CV residuals"
  }
  cal <- coef(lm(cv$observed ~ cv$predicted))
  structure(list(residuals = res, moran = mt,
                 calibration = c(intercept = cal[[1]], slope = cal[[2]]),
                 metrics = object$metrics,
                 geometry = if (inherits(object$data, "sf"))
                   sf::st_geometry(object$data) else NULL),
            class = "spat_diagnostics")
}

#' @export
print.spat_diagnostics <- function(x, ...) {
  cat("<spatML residual diagnostics>\n")
  cat(sprintf("  Calibration: observed = %.3f + %.3f x predicted\n",
              x$calibration[["intercept"]], x$calibration[["slope"]]))
  if (!is.null(x$moran)) {
    cat(sprintf("  Residual Moran's I = %.4f (z = %.2f, p = %s%s)\n", x$moran$I,
                x$moran$z, format.pval(x$moran$p_value, digits = 3),
                if (x$moran$nsim > 0)
                  sprintf("; permutation p = %s", format.pval(x$moran$p_sim, digits = 3))
                else ""))
    if (x$moran$p_value < 0.05) {
      cat("  Residuals are spatially autocorrelated: consider spatial features,\n",
          "  a spatial model, or kriging the residuals.\n", sep = "")
    } else {
      cat("  No evidence of residual spatial autocorrelation.\n")
    }
  }
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_diagnostics <- function(x, ...) {
  if (is.null(x$geometry)) stop("residual maps require sf model data.", call. = FALSE)
  d <- sf::st_sf(residual = x$residuals, geometry = x$geometry)
  poly <- .is_polygonal(d)
  p <- ggplot2::ggplot(d)
  if (poly) {
    p <- p + ggplot2::geom_sf(ggplot2::aes(fill = .data$residual), colour = "grey40",
                              linewidth = 0.1) +
      ggplot2::scale_fill_gradient2(name = "Residual", low = "#2166AC",
                                    mid = "grey95", high = "#B2182B")
  } else {
    p <- p + ggplot2::geom_sf(ggplot2::aes(colour = .data$residual), size = 2) +
      ggplot2::scale_colour_gradient2(name = "Residual", low = "#2166AC",
                                      mid = "grey95", high = "#B2182B")
  }
  p + ggplot2::labs(title = "Cross-validated residuals",
                    subtitle = if (!is.null(x$moran))
                      sprintf("Moran's I = %.3f, p = %s", x$moran$I,
                              format.pval(x$moran$p_value, digits = 3)) else NULL) +
    .theme_spat()
}
