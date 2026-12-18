#' Poisson point process regression
#'
#' Fits an inhomogeneous Poisson point process whose log intensity is a
#' linear function of the coordinates and of spatial covariates, using the
#' Berman-Turner quadrature approximation fitted as a weighted Poisson
#' generalised linear model.
#'
#' @param x A \code{spat_ppp} object (or input accepted by
#'   \code{\link{spat_ppp}}).
#' @param trend A one-sided formula for the log intensity in terms of
#'   \code{x}, \code{y} and the names of \code{covariates}, e.g.
#'   \code{~ x + y} or \code{~ poly(x, 2) + elevation}.
#' @param covariates A named list of functions \code{f(x, y)} returning
#'   covariate values at arbitrary locations.
#' @param nd Number of dummy points along each axis of the quadrature grid.
#' @return An object of class \code{spat_ppm} with the coefficient table
#'   (log-intensity scale), the fitted \code{glm}, AIC and a function
#'   \code{intensity(x, y)}.
#' @references Berman, M. and Turner, T. R. (1992). Approximating point
#'   process likelihoods with GLIM. \emph{Applied Statistics}, 41, 31-38.
#'   Baddeley, A. and Turner, R. (2000). Practical maximum pseudolikelihood
#'   for spatial point patterns. \emph{Australian and New Zealand Journal
#'   of Statistics}, 42, 283-322.
#' @examples
#' pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
#' fit <- spat_ppm(pp, ~ x + y)
#' fit
#' plot(fit)
#' @export
spat_ppm <- function(x, trend = ~ x + y, covariates = NULL, nd = 64) {
  pp <- .as_ppp(x)
  w <- pp$window
  gx <- w[1] + (seq_len(nd) - 0.5) * (w[2] - w[1]) / nd
  gy <- w[3] + (seq_len(nd) - 0.5) * (w[4] - w[3]) / nd
  dum <- expand.grid(x = gx, y = gy)
  U <- data.frame(x = c(pp$x, dum$x), y = c(pp$y, dum$y),
                  z = c(rep(1, pp$n), rep(0, nrow(dum))))
  ix <- pmin(floor((U$x - w[1]) / (w[2] - w[1]) * nd), nd - 1)
  iy <- pmin(floor((U$y - w[3]) / (w[4] - w[3]) * nd), nd - 1)
  cell <- ix + nd * iy
  cnt <- table(cell)
  U$wt <- (pp$area / nd^2) / as.numeric(cnt[as.character(cell)])
  for (nm in names(covariates)) U[[nm]] <- covariates[[nm]](U$x, U$y)
  U$.resp <- U$z / U$wt
  f <- stats::update(trend, .resp ~ .)
  fit <- suppressWarnings(stats::glm(f, family = stats::poisson(), weights = wt, data = U))
  sm <- summary(fit)$coefficients
  coefs <- data.frame(term = rownames(sm), estimate = sm[, 1], std_error = sm[, 2],
                      z = sm[, 3], p_value = sm[, 4], row.names = NULL)
  intensity <- function(x, y) {
    nd2 <- data.frame(x = x, y = y)
    for (nm in names(covariates)) nd2[[nm]] <- covariates[[nm]](x, y)
    as.numeric(stats::predict(fit, newdata = nd2, type = "response"))
  }
  structure(list(trend = trend, coefficients = coefs, glm = fit, intensity = intensity,
                 pattern = pp, nd = nd, AIC = stats::AIC(fit),
                 logLik = as.numeric(stats::logLik(fit))),
            class = "spat_ppm")
}

#' @export
print.spat_ppm <- function(x, digits = 4, ...) {
  cat("<Poisson point process regression (Berman-Turner)>\n")
  cat(sprintf("  Trend: %s   points = %d, dummy grid = %d x %d\n",
              paste(deparse(x$trend), collapse = " "), x$pattern$n, x$nd, x$nd))
  cf <- x$coefficients
  cf[-1] <- lapply(cf[-1], signif, digits)
  cf$sig <- .pstars(x$coefficients$p_value)
  print(cf, row.names = FALSE)
  cat("  Coefficients are on the log-intensity scale.\n")
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_ppm <- function(x, ...) {
  w <- x$pattern$window
  g <- expand.grid(x = seq(w[1], w[2], length.out = 100),
                   y = seq(w[3], w[4], length.out = 100))
  g$intensity <- x$intensity(g$x, g$y)
  ggplot2::ggplot(g, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_raster(ggplot2::aes(fill = .data$intensity)) +
    ggplot2::geom_point(data = data.frame(x = x$pattern$x, y = x$pattern$y),
                        colour = "white", size = 0.9) +
    ggplot2::scale_fill_viridis_c(name = "Fitted\nintensity", option = "inferno") +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(title = "Fitted point process intensity",
                  subtitle = paste(deparse(x$trend), collapse = " "), x = NULL, y = NULL) +
    .theme_spat()
}

#' Simulate spatially autocorrelated data
#'
#' Generates data for simulation studies, teaching and benchmarking: random
#' locations in the unit square, two covariates (one spatially smooth, one
#' unstructured) and a response equal to a linear predictor plus a
#' Gaussian random field with exponential covariance and a nugget. A binary
#' response can be produced by thresholding.
#'
#' @param n Number of locations.
#' @param range Range parameter of the exponential covariance (in units of
#'   the unit square).
#' @param sill Partial sill (variance of the spatial field).
#' @param nugget Nugget variance (unstructured noise).
#' @param beta Coefficients for the intercept, \code{x1} and \code{x2}.
#' @param binary Logical; if \code{TRUE} the response is the indicator that
#'   the latent continuous response exceeds its median.
#' @param coords Optional two-column matrix of locations (overrides
#'   \code{n}).
#' @param seed Optional random seed.
#' @return An \code{sf} object (no CRS) with columns \code{y}, \code{x1},
#'   \code{x2}, \code{field} (the simulated spatial effect) and coordinates
#'   \code{cx}, \code{cy}.
#' @examples
#' sim <- spat_simulate(n = 200, range = 0.2, seed = 1)
#' spat_map(sim, "y")
#' @export
spat_simulate <- function(n = 300, range = 0.15, sill = 1, nugget = 0.2,
                          beta = c(0, 1, 0.5), binary = FALSE, coords = NULL,
                          seed = NULL) {
  .set_seed(seed)
  cc <- coords %||% cbind(runif(n), runif(n))
  n <- nrow(cc)
  if (n > 3000) stop("simulation is limited to 3000 locations.", call. = FALSE)
  D <- .dist_matrix(cc)
  L <- chol(sill * exp(-D / range) + diag(1e-8, n))
  field <- as.numeric(crossprod(L, rnorm(n)))
  x1 <- sin(2 * pi * cc[, 1]) + cos(2 * pi * cc[, 2]) + rnorm(n, sd = 0.3)
  x2 <- rnorm(n)
  y <- beta[1] + beta[2] * x1 + beta[3] * x2 + field + rnorm(n, sd = sqrt(nugget))
  if (binary) y <- factor(y > stats::median(y), labels = c("no", "yes"))
  sf::st_as_sf(data.frame(y = y, x1 = x1, x2 = x2, field = field,
                          cx = cc[, 1], cy = cc[, 2]),
               coords = c("cx", "cy"), remove = FALSE)
}
