#' Permutation variable importance
#'
#' Model-agnostic importance: the increase in prediction error when the
#' values of one predictor are randomly permuted, averaged over
#' \code{nsim} permutations.
#'
#' @param object A \code{spat_ml} object.
#' @param data Data on which importance is computed; defaults to the
#'   training data. Supplying held-out data gives an out-of-sample measure.
#' @param nsim Number of permutations per variable.
#' @param metric Loss metric; defaults to \code{"RMSE"} for regression and
#'   \code{"Brier"} for classification (any loss accepted by
#'   \code{\link{spat_evaluate}}, such as \code{"MAE"} or \code{"logloss"}).
#' @param seed Optional random seed.
#' @return A data frame of class \code{spat_importance} with columns
#'   \code{variable}, \code{importance} (mean increase in the metric) and
#'   \code{sd}, sorted by importance.
#' @examples
#' m <- spat_ml(log(zinc) ~ elev + sqrt(dist) + ffreq, meuse_soil, "lm",
#'              validation = "none")
#' imp <- spat_importance(m, nsim = 5, seed = 1)
#' imp
#' plot(imp)
#' @export
spat_importance <- function(object, data = NULL, nsim = 10,
                            metric = NULL, seed = NULL) {
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  metric <- metric %||% .loss_metric(object$task)
  .set_seed(seed)
  d <- .drop_geom(data %||% object$data)
  y <- .yvec(object$formula, d, object$task, object$classes[2])
  f <- function(dd) spat_evaluate(observed = y,
                                  predicted = object$learner$predict(object$model, dd),
                                  task = object$task, metrics = metric)[[1]]
  base <- f(d)
  res <- lapply(object$predictors, function(v) {
    s <- vapply(seq_len(nsim), function(i) {
      dd <- d; dd[[v]] <- dd[[v]][sample.int(nrow(dd))]
      f(dd) - base
    }, numeric(1))
    data.frame(variable = v, importance = mean(s), sd = sd(s))
  })
  out <- do.call(rbind, res)
  out <- out[order(-out$importance), ]
  row.names(out) <- NULL
  structure(out, class = c("spat_importance", "data.frame"), metric = metric,
            baseline = base)
}

#' @rdname spatML-plots
#' @export
plot.spat_importance <- function(x, ...) {
  d <- as.data.frame(unclass(x))
  d$variable <- factor(d$variable, levels = rev(d$variable))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$importance, y = .data$variable)) +
    ggplot2::geom_col(fill = "#2C7BB6", width = 0.6) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$importance - .data$sd,
                                         xmax = .data$importance + .data$sd),
                            height = 0.2, colour = "grey30") +
    ggplot2::labs(title = "Permutation importance",
                  x = sprintf("Increase in %s", attr(x, "metric")), y = NULL) +
    .theme_spat()
}

#' Shapley value explanations for spatial models
#'
#' Computes model-agnostic Shapley values for every observation and
#' predictor with the Monte Carlo permutation algorithm of Strumbelj and
#' Kononenko (2014). Each value is the contribution of a predictor to the
#' difference between that observation's prediction and the average
#' prediction. Because the explanations are attached to locations, they can
#' be mapped (\code{\link{spat_xai_map}}) and tested for spatial structure
#' (\code{summary()}), revealing where and how strongly each predictor
#' drives the model.
#'
#' @param object A \code{spat_ml} object.
#' @param newdata Observations to explain (an \code{sf} object keeps the
#'   locations for mapping). Defaults to the training data.
#' @param features Predictors to explain; defaults to all.
#' @param nsim Number of Monte Carlo samples per observation and feature.
#'   Larger values reduce Monte Carlo error.
#' @param background Reference distribution for the "absent feature"
#'   values: \code{"global"} (the training data, the classical choice),
#'   \code{"local"} (for each observation, its \code{k_local} nearest
#'   training locations), or a data frame of reference rows. With the local
#'   reference, each Shapley value answers a spatial question: why does the
#'   prediction here differ from predictions in the surrounding area?
#' @param n_background Maximum number of rows of a global background
#'   (sampled).
#' @param k_local Neighbourhood size for \code{background = "local"}.
#' @param seed Optional random seed.
#' @return An object of class \code{spat_explain} with elements
#'   \code{shap} (data frame of Shapley values), \code{values} (feature
#'   values), \code{prediction}, \code{baseline} (mean prediction over the
#'   reference distribution; one value per observation for a local
#'   reference), \code{geometry}, \code{background} and \code{nsim}. By
#'   construction \code{rowSums(shap) + baseline} approximates
#'   \code{prediction}.
#' @references Strumbelj, E. and Kononenko, I. (2014). Explaining
#'   prediction models and individual predictions with feature
#'   contributions. \emph{Knowledge and Information Systems}, 41, 647-665.
#'   Li, Z. (2022). Extracting spatial effects from machine learning model
#'   using local interpretation method: an example of SHAP and XGBoost.
#'   \emph{Computers, Environment and Urban Systems}, 96, 101845.
#' @examples
#' m <- spat_ml(log(zinc) ~ elev + sqrt(dist) + ffreq, meuse_soil, "lm",
#'              validation = "none")
#' ex <- spat_explain(m, nsim = 20, seed = 1)
#' summary(ex)
#' spat_xai_map(ex, "dist")
#' @export
spat_explain <- function(object, newdata = NULL, features = NULL, nsim = 50,
                         background = "global", n_background = 200, k_local = 30,
                         seed = NULL) {
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  .set_seed(seed)
  X <- newdata %||% object$data
  local <- identical(background, "local")
  bg <- if (is.character(background)) object$data else background
  if (local && (!inherits(X, "sf") || !inherits(object$data, "sf"))) {
    stop("a local background requires sf data with locations.", call. = FALSE)
  }
  vars <- object$predictors
  features <- features %||% vars
  if (!all(features %in% vars)) {
    stop("unknown features: ", paste(setdiff(features, vars), collapse = ", "),
         call. = FALSE)
  }
  Xd <- .drop_geom(X)[, vars, drop = FALSE]
  Bd <- .drop_geom(bg)[, vars, drop = FALSE]
  n <- nrow(Xd); p <- length(vars)
  nbr <- NULL
  if (local) {
    k_local <- min(k_local, nrow(Bd))
    Dl <- .dist_matrix(.coords(X), .coords(object$data), .is_longlat(X))
    nbr <- t(apply(Dl, 1, function(r) order(r)[seq_len(k_local)]))
    if (k_local == 1) nbr <- matrix(nbr, ncol = 1)
  } else if (nrow(Bd) > n_background) {
    Bd <- Bd[sample.int(nrow(Bd), n_background), , drop = FALSE]
  }
  pf <- function(dd) object$learner$predict(object$model, dd)
  chunk <- max(1L, floor(2e5 / (2 * n)))
  phi <- matrix(0, n, length(features), dimnames = list(NULL, features))
  for (jn in features) {
    j <- match(jn, vars)
    acc <- numeric(n)
    done <- 0L
    while (done < nsim) {
      m <- min(chunk, nsim - done)
      plus <- vector("list", p); minus <- vector("list", p)
      xi <- rep(seq_len(n), times = m)
      brow <- if (local) nbr[cbind(xi, sample.int(k_local, n * m, replace = TRUE))]
              else sample.int(nrow(Bd), n * m, replace = TRUE)
      U <- matrix(runif(n * m * p), n * m, p)
      before <- U < U[, j]
      for (k in seq_len(p)) {
        b <- Bd[[k]][brow]
        xv <- Xd[[k]][xi]
        if (k == j) {
          plus[[k]] <- xv
          minus[[k]] <- b
        } else {
          sel <- before[, k]
          b[sel] <- xv[sel]
          plus[[k]] <- b
          minus[[k]] <- b
        }
      }
      names(plus) <- names(minus) <- vars
      both <- rbind(data.frame(plus, check.names = FALSE, stringsAsFactors = FALSE),
                    data.frame(minus, check.names = FALSE, stringsAsFactors = FALSE))
      pr <- pf(both)
      diffm <- pr[seq_len(n * m)] - pr[n * m + seq_len(n * m)]
      acc <- acc + rowsum(diffm, xi, reorder = TRUE)[, 1]
      done <- done + m
    }
    phi[, jn] <- acc / nsim
  }
  pred <- pf(Xd)
  pb <- pf(Bd)
  base <- if (local) as.numeric(rowMeans(matrix(pb[nbr], nrow(nbr)))) else mean(pb)
  structure(list(shap = as.data.frame(phi), values = Xd[, features, drop = FALSE],
                 prediction = pred, baseline = base,
                 geometry = if (inherits(X, c("sf", "sfc"))) sf::st_geometry(X) else NULL,
                 features = features, complete = setequal(features, vars),
                 background = if (local) sprintf("local (%d nearest locations)", k_local)
                              else "global",
                 measure = "Shapley value", nsim = nsim, algorithm = object$algorithm),
            class = "spat_explain")
}

#' @export
print.spat_explain <- function(x, ...) {
  cat("<spatML Shapley explanation>\n")
  cat(sprintf("  Observations : %d\n", nrow(x$shap)))
  cat(sprintf("  Features     : %s\n", paste(x$features, collapse = ", ")))
  cat(sprintf("  Reference    : %s\n", x$background %||% "global"))
  cat(sprintf("  Baseline     : %s (mean prediction%s)\n", .fmt(mean(x$baseline)),
              if (length(x$baseline) > 1) ", averaged over local references" else ""))
  cat(sprintf("  MC samples   : %d per observation and feature\n", x$nsim))
  if (isTRUE(x$complete)) {
    gap <- mean(abs(rowSums(x$shap) + x$baseline - x$prediction))
    cat(sprintf("  Additivity   : mean |sum(phi) + baseline - prediction| = %s\n",
                .fmt(gap, 3)))
  }
  cat("Use summary() for importance and spatial structure of contributions.\n")
  invisible(x)
}

#' Summarise Shapley explanations and their spatial structure
#'
#' @param object A \code{spat_explain} object.
#' @param w Optional \code{spat_weights}; by default six nearest neighbours
#'   (points) or queen contiguity (polygons) are used.
#' @param ... Unused.
#' @return A data frame with, for each feature, the mean absolute value of
#'   the explanation (\code{mean_abs}, global importance), its \code{mean}
#'   and \code{sd}, and Moran's I (with p-value) of the contributions.
#'   Significant positive Moran's I indicates that the effect of the feature
#'   varies smoothly over space (spatial non-stationarity of the
#'   explanation).
#' @export
summary.spat_explain <- function(object, w = NULL, ...) {
  sh <- object$shap
  wt <- NULL
  if (!is.null(object$geometry)) {
    gsf <- sf::st_sf(id = seq_len(nrow(sh)), geometry = object$geometry)
    wt <- .as_weights(w, gsf)
  }
  out <- do.call(rbind, lapply(names(sh), function(v) {
    phi <- sh[[v]]
    mi <- if (!is.null(wt) && sd(phi) > 0) spat_moran(phi, wt, nsim = 0) else NULL
    data.frame(feature = v, mean_abs = mean(abs(phi)), mean = mean(phi),
               sd = sd(phi), moran_I = if (is.null(mi)) NA_real_ else mi$I,
               moran_p = if (is.null(mi)) NA_real_ else mi$p_value)
  }))
  out <- out[order(-out$mean_abs), ]
  row.names(out) <- NULL
  attr(out, "measure") <- object$measure %||% "Shapley value"
  class(out) <- c("spat_explain_summary", "data.frame")
  out
}

#' @export
print.spat_explain_summary <- function(x, digits = 4, ...) {
  cat(sprintf("<%s importance and spatial structure of contributions>\n",
              attr(x, "measure") %||% "Shapley value"))
  y <- as.data.frame(unclass(x))
  num <- vapply(y, is.numeric, logical(1))
  y[num] <- lapply(y[num], signif, digits)
  y$sig <- .pstars(x$moran_p)
  print(y, row.names = FALSE)
  cat("moran_I: spatial autocorrelation of each feature's contributions\n")
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_explain <- function(x, type = c("summary", "dependence"), feature = NULL, ...) {
  type <- match.arg(type)
  sh <- x$shap
  if (type == "summary") {
    ord <- names(sort(colMeans(abs(sh))))
    long <- do.call(rbind, lapply(names(sh), function(v) {
      val <- x$values[[v]]
      sc <- if (is.numeric(val) && sd(val) > 0) {
        (rank(val) - 1) / (length(val) - 1)
      } else rep(NA_real_, length(val))
      data.frame(feature = v, shap = sh[[v]], value = sc)
    }))
    long$feature <- factor(long$feature, levels = ord)
    ggplot2::ggplot(long, ggplot2::aes(x = .data$shap, y = .data$feature,
                                       colour = .data$value)) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
      ggplot2::geom_jitter(height = 0.2, width = 0, alpha = 0.7, size = 1.4) +
      ggplot2::scale_colour_gradient(low = "#2C7BB6", high = "#D7191C",
                                     name = "Feature\nvalue", breaks = c(0, 1),
                                     labels = c("low", "high"), na.value = "grey50") +
      ggplot2::labs(title = paste(x$measure %||% "Shapley value", "summary"),
                    x = x$measure %||% "Shapley value", y = NULL) +
      .theme_spat()
  } else {
    feature <- feature %||% names(sort(-colMeans(abs(sh))))[1]
    d <- data.frame(value = x$values[[feature]], shap = sh[[feature]])
    ggplot2::ggplot(d, ggplot2::aes(x = .data$value, y = .data$shap)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
      ggplot2::geom_point(alpha = 0.7, colour = "#2C7BB6") +
      ggplot2::labs(title = sprintf("Dependence: %s", feature),
                    x = feature, y = x$measure %||% "Shapley value") +
      .theme_spat()
  }
}

#' Map Shapley explanations
#'
#' Maps the contribution of one or more predictors to the model predictions
#' across space, the core visual of spatially explainable machine learning:
#' it shows not only whether a variable matters, but where.
#'
#' @param explanation A \code{spat_explain} or \code{spat_lime} object
#'   computed on \code{sf} data.
#' @param features Feature(s) to map. Defaults to the most important one.
#'   Several features are shown as facets on a common scale.
#' @param type \code{"shap"} for contributions or \code{"value"} for the
#'   raw feature values.
#' @param point_size Point size for point data.
#' @return A \code{ggplot} object.
#' @examples
#' m <- spat_ml(log(zinc) ~ elev + sqrt(dist), meuse_soil, "lm",
#'              validation = "none")
#' ex <- spat_explain(m, nsim = 20, seed = 1)
#' spat_xai_map(ex, c("elev", "dist"))
#' @export
spat_xai_map <- function(explanation, features = NULL, type = c("shap", "value"),
                         point_size = 2) {
  type <- match.arg(type)
  if (!inherits(explanation, "spat_explain")) {
    stop("'explanation' must be a 'spat_explain' object.", call. = FALSE)
  }
  if (is.null(explanation$geometry)) {
    stop("no locations stored; explain sf data to map contributions.", call. = FALSE)
  }
  sh <- explanation$shap
  features <- features %||% names(sort(-colMeans(abs(sh))))[1]
  src <- if (type == "shap") sh else explanation$values
  long <- do.call(rbind, lapply(features, function(v) {
    sf::st_sf(feature = v, value = as.numeric(src[[v]]), geometry = explanation$geometry)
  }))
  long$feature <- factor(long$feature, levels = features)
  poly <- .is_polygonal(long)
  p <- ggplot2::ggplot(long)
  if (poly) {
    p <- p + ggplot2::geom_sf(ggplot2::aes(fill = .data$value), colour = "grey40",
                              linewidth = 0.1)
  } else {
    p <- p + ggplot2::geom_sf(ggplot2::aes(colour = .data$value), size = point_size)
  }
  if (type == "shap") {
    sc <- if (poly) ggplot2::scale_fill_gradient2 else ggplot2::scale_colour_gradient2
    p <- p + sc(name = gsub(" ", "\n", explanation$measure %||% "Shapley value"),
                low = "#2166AC", mid = "grey95",
                high = "#B2182B", midpoint = 0)
  } else {
    sc <- if (poly) ggplot2::scale_fill_viridis_c else ggplot2::scale_colour_viridis_c
    p <- p + sc(name = "Value")
  }
  if (length(features) > 1) p <- p + ggplot2::facet_wrap(~feature)
  p + ggplot2::labs(title = if (type == "shap") "Spatial distribution of feature contributions"
                    else "Feature values",
                    subtitle = if (length(features) == 1) features else NULL) +
    .theme_spat()
}
