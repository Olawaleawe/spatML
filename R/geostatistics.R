#' Empirical semivariogram
#'
#' Estimates the empirical semivariogram with the classical Matheron
#' estimator \eqn{\hat\gamma(h) = \frac{1}{2N(h)}\sum (z_i - z_j)^2}. If the
#' formula contains covariates, the variogram of ordinary least squares
#' residuals is returned (useful before universal kriging).
#'
#' @param x An \code{sf} object of points.
#' @param formula A formula such as \code{log(zinc) ~ 1} or
#'   \code{log(zinc) ~ sqrt(dist)}.
#' @param cutoff Maximum distance considered. Defaults to one third of the
#'   bounding box diagonal.
#' @param width Width of the distance bins. Defaults to \code{cutoff / 15}.
#' @return A data frame of class \code{spat_variogram} with columns
#'   \code{np} (number of pairs), \code{dist} (mean distance in the bin)
#'   and \code{gamma} (semivariance).
#' @examples
#' v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
#' v
#' plot(v)
#' @export
spat_variogram <- function(x, formula, cutoff = NULL, width = NULL) {
  if (!inherits(x, "sf")) stop("'x' must be an sf object.", call. = FALSE)
  z <- .geo_response(x, formula)
  cc <- .coords(x)
  D <- .dist_matrix(cc, cc, .is_longlat(x))
  if (is.null(cutoff)) {
    bb <- sf::st_bbox(x)
    cutoff <- sqrt((bb[["xmax"]] - bb[["xmin"]])^2 +
                     (bb[["ymax"]] - bb[["ymin"]])^2) / 3
  }
  if (is.null(width)) width <- cutoff / 15
  ut <- upper.tri(D)
  h <- D[ut]
  g <- (outer(z, z, "-")^2)[ut] / 2
  keep <- h <= cutoff & h > 0
  bin <- ceiling(h[keep] / width)
  agg <- data.frame(
    np = as.numeric(tapply(h[keep], bin, length)),
    dist = as.numeric(tapply(h[keep], bin, mean)),
    gamma = as.numeric(tapply(g[keep], bin, mean)))
  structure(agg, class = c("spat_variogram", "data.frame"), cutoff = cutoff,
            width = width, formula = formula, sample_var = var(z))
}

.geo_response <- function(x, formula) {
  d <- sf::st_drop_geometry(x)
  mf <- model.frame(formula, d, na.action = NULL)
  y <- model.response(mf)
  if (anyNA(y)) stop("missing values in the response are not allowed.", call. = FALSE)
  if (length(attr(terms(formula), "term.labels")) > 0) {
    y <- stats::residuals(lm(formula, data = d))
  }
  as.numeric(y)
}

#' @rdname spatML-plots
#' @export
plot.spat_variogram <- function(x, ...) {
  d <- as.data.frame(unclass(x))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$dist, y = .data$gamma)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$np), colour = "#2C7BB6") +
    ggplot2::scale_size_continuous(name = "Pairs", range = c(1.5, 4)) +
    ggplot2::expand_limits(x = 0, y = 0) +
    ggplot2::labs(title = "Empirical semivariogram",
                  subtitle = deparse(attr(x, "formula")),
                  x = "Distance", y = "Semivariance") +
    .theme_spat()
}

.vgm_fun <- function(model, h, nugget, psill, range) {
  hr <- h / range
  g <- switch(model,
    exponential = psill * (1 - exp(-hr)),
    gaussian = psill * (1 - exp(-hr^2)),
    spherical = ifelse(hr < 1, psill * (1.5 * hr - 0.5 * hr^3), psill),
    stop("unknown variogram model '", model, "'.", call. = FALSE))
  ifelse(h > 0, nugget + g, 0)
}

#' Fit a theoretical variogram model
#'
#' Fits exponential, spherical or Gaussian variogram models (with nugget)
#' to an empirical variogram by weighted least squares with Cressie's
#' weights \eqn{N(h)/\gamma(h;\theta)^2}.
#'
#' @param v A \code{spat_variogram} object.
#' @param model \code{"exponential"}, \code{"spherical"},
#'   \code{"gaussian"}, or \code{"auto"} to fit all three and keep the one
#'   with the smallest weighted sum of squares.
#' @param start Optional named vector of starting values
#'   (\code{nugget}, \code{psill}, \code{range}).
#' @param fix_nugget Optional fixed nugget value.
#' @return An object of class \code{spat_varfit} with the model name,
#'   estimated parameters (\code{nugget}, \code{psill}, \code{range}), the
#'   effective (practical) range, the weighted sum of squares and the
#'   empirical variogram.
#' @details Parameterisations follow \pkg{gstat}: exponential
#'   \eqn{c_0 + c_1(1 - e^{-h/a})}, spherical
#'   \eqn{c_0 + c_1(1.5h/a - 0.5(h/a)^3)} for \eqn{h<a}, and Gaussian
#'   \eqn{c_0 + c_1(1 - e^{-(h/a)^2})}.
#' @references Cressie, N. (1985). Fitting variogram models by weighted
#'   least squares. \emph{Mathematical Geology}, 17, 563-586.
#' @examples
#' v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
#' fit <- spat_varfit(v, model = "auto")
#' fit
#' plot(fit)
#' @export
spat_varfit <- function(v, model = c("exponential", "spherical", "gaussian", "auto"),
                        start = NULL, fix_nugget = NULL) {
  model <- match.arg(model)
  if (!inherits(v, "spat_variogram")) stop("'v' must be a 'spat_variogram'.", call. = FALSE)
  if (model == "auto") {
    fits <- lapply(c("exponential", "spherical", "gaussian"),
                   function(m) spat_varfit(v, m, start, fix_nugget))
    best <- fits[[which.min(vapply(fits, function(f) f$sse, numeric(1)))]]
    best$candidates <- data.frame(
      model = vapply(fits, function(f) f$model, character(1)),
      sse = vapply(fits, function(f) f$sse, numeric(1)))
    return(best)
  }
  h <- v$dist; g <- v$gamma; np <- v$np
  st <- start %||% c(nugget = min(g) * 0.5, psill = max(max(g) - min(g) * 0.5, 1e-8),
                     range = attr(v, "cutoff") / 3)
  if (!is.null(fix_nugget)) st["nugget"] <- fix_nugget
  obj <- function(p) {
    nug <- if (is.null(fix_nugget)) exp(p[1]) - 1e-12 else fix_nugget
    gm <- .vgm_fun(model, h, max(nug, 0), exp(p[2]), exp(p[3]))
    sum(np * ((g - gm) / gm)^2)
  }
  p0 <- c(log(st[["nugget"]] + 1e-12), log(st[["psill"]]), log(st[["range"]]))
  opt <- optim(p0, obj, method = "Nelder-Mead", control = list(maxit = 5000, reltol = 1e-12))
  opt <- optim(opt$par, obj, method = "BFGS", control = list(maxit = 1000))
  pars <- c(nugget = if (is.null(fix_nugget)) max(exp(opt$par[1]) - 1e-12, 0) else fix_nugget,
            psill = exp(opt$par[2]), range = exp(opt$par[3]))
  eff <- switch(model, exponential = 3 * pars[["range"]],
                gaussian = sqrt(3) * pars[["range"]], spherical = pars[["range"]])
  structure(list(model = model, params = pars, effective_range = eff,
                 sse = opt$value, variogram = v, convergence = opt$convergence),
            class = "spat_varfit")
}

#' @export
print.spat_varfit <- function(x, ...) {
  cat("<Fitted variogram model>\n")
  cat(sprintf("  Model           : %s\n", x$model))
  cat(sprintf("  Nugget          : %s\n", .fmt(x$params[["nugget"]])))
  cat(sprintf("  Partial sill    : %s\n", .fmt(x$params[["psill"]])))
  cat(sprintf("  Range parameter : %s (effective range %s)\n",
              .fmt(x$params[["range"]]), .fmt(x$effective_range)))
  cat(sprintf("  Nugget/sill     : %.3f\n",
              x$params[["nugget"]] / sum(x$params[c("nugget", "psill")])))
  cat(sprintf("  Weighted SSE    : %s\n", .fmt(x$sse)))
  if (!is.null(x$candidates)) {
    cat("  Candidate models (weighted SSE):\n")
    for (i in seq_len(nrow(x$candidates))) {
      cat(sprintf("    %-12s %s\n", x$candidates$model[i], .fmt(x$candidates$sse[i])))
    }
  }
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_varfit <- function(x, ...) {
  v <- as.data.frame(unclass(x$variogram))
  hh <- seq(1e-6, attr(x$variogram, "cutoff"), length.out = 200)
  curve <- data.frame(dist = hh, gamma = .vgm_fun(x$model, hh, x$params[["nugget"]],
                                                   x$params[["psill"]],
                                                   x$params[["range"]]))
  ggplot2::ggplot(v, ggplot2::aes(x = .data$dist, y = .data$gamma)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$np), colour = "#2C7BB6") +
    ggplot2::geom_line(data = curve, colour = "#B2182B", linewidth = 0.9) +
    ggplot2::scale_size_continuous(name = "Pairs", range = c(1.5, 4)) +
    ggplot2::expand_limits(x = 0, y = 0) +
    ggplot2::labs(title = sprintf("Fitted %s variogram", x$model),
                  subtitle = sprintf("nugget = %s, partial sill = %s, range = %s",
                                     .fmt(x$params[["nugget"]], 3),
                                     .fmt(x$params[["psill"]], 3),
                                     .fmt(x$params[["range"]], 3)),
                  x = "Distance", y = "Semivariance") +
    .theme_spat()
}

.cov_fun <- function(fit, h) {
  sill <- fit$params[["nugget"]] + fit$params[["psill"]]
  sill - .vgm_fun(fit$model, h, fit$params[["nugget"]], fit$params[["psill"]],
                  fit$params[["range"]])
}

.krige_core <- function(cc, y, Fx, c0, F0, fit, longlat) {
  n <- nrow(cc); p <- ncol(Fx)
  C <- .cov_fun(fit, .dist_matrix(cc, cc, longlat))
  A <- rbind(cbind(C, Fx), cbind(t(Fx), matrix(0, p, p)))
  B <- rbind(c0, t(F0))
  sol <- solve(A, B)
  lam <- sol[seq_len(n), , drop = FALSE]
  mu <- sol[n + seq_len(p), , drop = FALSE]
  pred <- as.numeric(crossprod(lam, y))
  sill <- fit$params[["nugget"]] + fit$params[["psill"]]
  v <- sill - colSums(lam * c0) - colSums(mu * t(F0))
  list(pred = pred, var = pmax(v, 0))
}

#' Ordinary and universal kriging
#'
#' Predicts a spatially continuous variable at new locations from a fitted
#' variogram model, with kriging variances. A formula with only an
#' intercept gives ordinary kriging; covariates give universal kriging
#' (kriging with external drift).
#'
#' @param x An \code{sf} object of observed points.
#' @param formula Model formula, e.g. \code{log(zinc) ~ 1} or
#'   \code{log(zinc) ~ sqrt(dist)}.
#' @param newdata An \code{sf} object of prediction locations containing
#'   any covariates in \code{formula}.
#' @param model A \code{spat_varfit} object (the variogram of the response
#'   for ordinary kriging, of the residuals for universal kriging).
#' @param block_size Number of prediction locations solved at once (a
#'   memory and speed trade-off).
#' @return \code{newdata} with added columns \code{pred}, \code{var} and
#'   \code{se}, with class \code{spat_krige}.
#' @details A global neighbourhood is used: all observations enter every
#'   prediction. This is exact and fast for up to a few thousand
#'   observations.
#' @examples
#' v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
#' fit <- spat_varfit(v, "spherical")
#' kr <- spat_krige(meuse_soil, log(zinc) ~ 1, meuse_grid, fit)
#' plot(kr)
#' @export
spat_krige <- function(x, formula, newdata, model, block_size = 2000) {
  if (!inherits(model, "spat_varfit")) stop("'model' must be a 'spat_varfit'.", call. = FALSE)
  d <- sf::st_drop_geometry(x)
  mf <- model.frame(formula, d)
  y <- as.numeric(model.response(mf))
  tt <- stats::delete.response(terms(formula))
  Fx <- stats::model.matrix(tt, d)
  nd <- sf::st_drop_geometry(newdata)
  F0all <- stats::model.matrix(tt, model.frame(tt, nd))
  cc <- .coords(x); c0all <- .coords(newdata)
  longlat <- .is_longlat(x)
  m <- nrow(c0all)
  pred <- numeric(m); vv <- numeric(m)
  for (s in split(seq_len(m), ceiling(seq_len(m) / block_size))) {
    c0 <- .cov_fun(model, .dist_matrix(cc, c0all[s, , drop = FALSE], longlat))
    r <- .krige_core(cc, y, Fx, c0, F0all[s, , drop = FALSE], model, longlat)
    pred[s] <- r$pred; vv[s] <- r$var
  }
  out <- newdata
  out$pred <- pred; out$var <- vv; out$se <- sqrt(vv)
  attr(out, "krige_info") <- list(formula = formula, model = model$model,
                                  type = if (ncol(Fx) == 1) "ordinary" else "universal")
  class(out) <- c("spat_krige", class(out))
  out
}

#' @rdname spatML-plots
#' @export
plot.spat_krige <- function(x, what = c("pred", "se"), ...) {
  what <- match.arg(what)
  y <- x; class(y) <- setdiff(class(y), "spat_krige")
  info <- attr(x, "krige_info")
  cc <- .coords(y)
  d <- data.frame(x = cc[, 1], y = cc[, 2], value = y[[what]])
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = if (what == "pred") "Prediction" else "Std. error",
                                  option = if (what == "pred") "viridis" else "magma") +
    ggplot2::coord_equal() +
    ggplot2::labs(title = sprintf("%s kriging %s", .title_case(info$type),
                                  if (what == "pred") "predictions" else "standard errors"),
                  subtitle = deparse(info$formula), x = NULL, y = NULL) +
    .theme_spat()
}

.title_case <- function(s) paste0(toupper(substring(s, 1, 1)), substring(s, 2))

#' Leave-one-out cross-validation of kriging
#'
#' @inheritParams spat_krige
#' @return A data frame with \code{observed}, \code{pred}, \code{var},
#'   \code{residual} and \code{zscore}, and attribute \code{metrics}
#'   (RMSE, MAE, mean error, mean squared z-score).
#' @examples
#' v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
#' cv <- spat_krige_cv(meuse_soil, log(zinc) ~ 1, spat_varfit(v, "spherical"))
#' attr(cv, "metrics")
#' @export
spat_krige_cv <- function(x, formula, model) {
  d <- sf::st_drop_geometry(x)
  y <- as.numeric(model.response(model.frame(formula, d)))
  tt <- stats::delete.response(terms(formula))
  Fx <- stats::model.matrix(tt, d)
  cc <- .coords(x); longlat <- .is_longlat(x)
  n <- length(y)
  res <- t(vapply(seq_len(n), function(i) {
    c0 <- .cov_fun(model, .dist_matrix(cc[-i, , drop = FALSE], cc[i, , drop = FALSE], longlat))
    r <- .krige_core(cc[-i, , drop = FALSE], y[-i], Fx[-i, , drop = FALSE], c0,
                     Fx[i, , drop = FALSE], model, longlat)
    c(r$pred, r$var)
  }, numeric(2)))
  out <- data.frame(observed = y, pred = res[, 1], var = res[, 2])
  out$residual <- out$observed - out$pred
  out$zscore <- out$residual / sqrt(out$var)
  attr(out, "metrics") <- c(RMSE = sqrt(mean(out$residual^2)),
                            MAE = mean(abs(out$residual)),
                            ME = mean(out$residual),
                            MSDR = mean(out$zscore^2))
  out
}

#' Regular prediction grid
#'
#' Creates a regular grid of points covering an \code{sf} object, clipped
#' to its convex hull (points) or union (polygons).
#'
#' @param x An \code{sf} object.
#' @param cellsize Grid spacing in CRS units. Defaults to 1/50 of the
#'   longer side of the bounding box.
#' @param clip Logical; clip the grid to the study area.
#' @return An \code{sf} object of grid points with columns \code{x} and
#'   \code{y}.
#' @examples
#' g <- spat_grid(meuse_soil, cellsize = 100)
#' nrow(g)
#' @export
spat_grid <- function(x, cellsize = NULL, clip = TRUE) {
  bb <- sf::st_bbox(x)
  if (is.null(cellsize)) {
    cellsize <- max(bb[["xmax"]] - bb[["xmin"]], bb[["ymax"]] - bb[["ymin"]]) / 50
  }
  g <- sf::st_make_grid(x, cellsize = cellsize, what = "centers")
  if (clip) {
    area <- if (.is_polygonal(x)) sf::st_union(x) else sf::st_convex_hull(sf::st_union(x))
    g <- g[lengths(sf::st_intersects(g, area)) > 0]
  }
  cc <- sf::st_coordinates(g)
  sf::st_sf(x = cc[, 1], y = cc[, 2], geometry = g)
}
