#' Construct a point pattern
#'
#' Creates a planar point pattern in a rectangular observation window.
#'
#' @param x An \code{sf} object of points, a data frame, or a two-column
#'   matrix of coordinates.
#' @param coords For data frames, the names of the coordinate columns.
#' @param window Numeric vector \code{c(xmin, xmax, ymin, ymax)} giving the
#'   rectangular observation window. Defaults to the bounding box of the
#'   points.
#' @return An object of class \code{spat_ppp} with elements \code{x},
#'   \code{y}, \code{window}, \code{n}, \code{area} and \code{intensity}.
#' @examples
#' pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
#' pp
#' plot(pp)
#' @export
spat_ppp <- function(x, coords = c("x", "y"), window = NULL) {
  if (inherits(x, c("sf", "sfc"))) {
    cc <- .coords(x)
  } else if (is.data.frame(x)) {
    if (!all(coords %in% names(x))) stop("coordinate columns not found.", call. = FALSE)
    cc <- cbind(x = x[[coords[1]]], y = x[[coords[2]]])
  } else if (is.matrix(x)) {
    cc <- .coords(x)
  } else {
    stop("unsupported input for 'x'.", call. = FALSE)
  }
  if (is.null(window)) window <- c(range(cc[, 1]), range(cc[, 2]))
  if (length(window) != 4 || window[2] <= window[1] || window[4] <= window[3]) {
    stop("'window' must be c(xmin, xmax, ymin, ymax).", call. = FALSE)
  }
  inside <- cc[, 1] >= window[1] & cc[, 1] <= window[2] &
    cc[, 2] >= window[3] & cc[, 2] <= window[4]
  if (any(!inside)) {
    warning(sum(!inside), " points outside the window were removed.", call. = FALSE)
    cc <- cc[inside, , drop = FALSE]
  }
  area <- (window[2] - window[1]) * (window[4] - window[3])
  structure(list(x = cc[, 1], y = cc[, 2], window = window, n = nrow(cc),
                 area = area, intensity = nrow(cc) / area),
            class = "spat_ppp")
}

#' @export
print.spat_ppp <- function(x, ...) {
  cat("<spatML point pattern>\n")
  cat(sprintf("  Points    : %d\n", x$n))
  cat(sprintf("  Window    : [%s, %s] x [%s, %s]\n", .fmt(x$window[1]),
              .fmt(x$window[2]), .fmt(x$window[3]), .fmt(x$window[4])))
  cat(sprintf("  Area      : %s\n", .fmt(x$area)))
  cat(sprintf("  Intensity : %s points per unit area\n", .fmt(x$intensity)))
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_ppp <- function(x, ...) {
  d <- data.frame(x = x$x, y = x$y)
  w <- x$window
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::annotate("rect", xmin = w[1], xmax = w[2], ymin = w[3], ymax = w[4],
                      fill = NA, colour = "grey40") +
    ggplot2::geom_point(colour = "#1B7837", size = 2, alpha = 0.8) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = "Point pattern", subtitle = sprintf("n = %d", x$n),
                  x = NULL, y = NULL) +
    .theme_spat()
}

.as_ppp <- function(x, ...) if (inherits(x, "spat_ppp")) x else spat_ppp(x, ...)

#' Kernel estimate of point pattern intensity
#'
#' Estimates the first-order intensity surface with an isotropic Gaussian
#' kernel. Edge effects are corrected exactly for the rectangular window by
#' dividing by the kernel mass falling inside the window (Diggle 1985).
#'
#' @param x A \code{spat_ppp} object (or input accepted by
#'   \code{\link{spat_ppp}}).
#' @param bandwidth Kernel standard deviation. Defaults to Scott's rule
#'   \eqn{\bar\sigma n^{-1/6}}.
#' @param n Grid resolution (number of cells along each axis).
#' @param edge Logical; apply edge correction.
#' @return An object of class \code{spat_kde}: a data frame with \code{x},
#'   \code{y} and \code{intensity} (points per unit area), with attributes
#'   \code{bandwidth} and \code{pattern}.
#' @references Diggle, P. J. (1985). A kernel method for smoothing point
#'   process data. \emph{Applied Statistics}, 34, 138-147.
#' @examples
#' pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
#' kd <- spat_kde(pp, bandwidth = 0.07)
#' plot(kd)
#' @export
spat_kde <- function(x, bandwidth = NULL, n = 128, edge = TRUE) {
  pp <- .as_ppp(x)
  w <- pp$window
  if (is.null(bandwidth)) {
    bandwidth <- mean(c(sd(pp$x), sd(pp$y))) * pp$n^(-1 / 6)
  }
  gx <- seq(w[1], w[2], length.out = n)
  gy <- seq(w[3], w[4], length.out = n)
  kx <- stats::dnorm(outer(gx, pp$x, "-"), sd = bandwidth)
  ky <- stats::dnorm(outer(gy, pp$y, "-"), sd = bandwidth)
  lam <- kx %*% t(ky)
  if (edge) {
    ex <- pnorm((w[2] - gx) / bandwidth) - pnorm((w[1] - gx) / bandwidth)
    ey <- pnorm((w[4] - gy) / bandwidth) - pnorm((w[3] - gy) / bandwidth)
    lam <- lam / outer(ex, ey)
  }
  out <- data.frame(x = rep(gx, times = n), y = rep(gy, each = n),
                    intensity = as.numeric(lam))
  structure(out, class = c("spat_kde", "data.frame"), bandwidth = bandwidth,
            pattern = pp)
}

#' @rdname spatML-plots
#' @export
plot.spat_kde <- function(x, points = TRUE, ...) {
  d <- as.data.frame(unclass(x))
  pp <- attr(x, "pattern")
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_raster(ggplot2::aes(fill = .data$intensity), interpolate = TRUE) +
    ggplot2::scale_fill_viridis_c(name = "Intensity", option = "inferno") +
    ggplot2::coord_equal(expand = FALSE)
  if (points) {
    p <- p + ggplot2::geom_point(data = data.frame(x = pp$x, y = pp$y),
                                 colour = "white", size = 0.9, alpha = 0.8)
  }
  p + ggplot2::labs(title = "Kernel intensity estimate",
                    subtitle = sprintf("Gaussian kernel, bandwidth = %s",
                                       .fmt(attr(x, "bandwidth"), 3)),
                    x = NULL, y = NULL) +
    .theme_spat()
}

.kfun <- function(px, py, r, w, area) {
  n <- length(px)
  dx <- abs(outer(px, px, "-")); dy <- abs(outer(py, py, "-"))
  d <- sqrt(dx^2 + dy^2)
  ew <- area / (((w[2] - w[1]) - dx) * ((w[4] - w[3]) - dy))
  diag(d) <- Inf
  o <- order(d)
  ds <- d[o]; es <- ew[o]
  cs <- cumsum(es)
  idx <- findInterval(r, ds)
  k <- ifelse(idx > 0, cs[pmax(idx, 1)], 0)
  area * k / (n * (n - 1))
}

#' Ripley's K and L functions
#'
#' Estimates Ripley's K function with translation edge correction for a
#' rectangular window, the variance-stabilised L function
#' \eqn{L(r) = \sqrt{K(r)/\pi}}, and pointwise Monte Carlo envelopes under
#' complete spatial randomness (CSR).
#'
#' @param x A \code{spat_ppp} object (or input accepted by
#'   \code{\link{spat_ppp}}).
#' @param r Distances at which to evaluate. Defaults to 100 values up to a
#'   quarter of the shorter window side.
#' @param nsim Number of CSR simulations for envelopes (0 to skip).
#' @param seed Optional random seed.
#' @return A data frame of class \code{spat_ripley} with columns \code{r},
#'   \code{K}, \code{K_theo}, \code{L}, and, if \code{nsim > 0},
#'   \code{L_lo} and \code{L_hi}.
#' @references Ripley, B. D. (1977). Modelling spatial patterns.
#'   \emph{Journal of the Royal Statistical Society B}, 39, 172-212.
#' @examples
#' pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
#' rk <- spat_ripley(pp, nsim = 39, seed = 1)
#' plot(rk)
#' @export
spat_ripley <- function(x, r = NULL, nsim = 99, seed = NULL) {
  pp <- .as_ppp(x)
  w <- pp$window
  if (is.null(r)) r <- seq(0, 0.25 * min(w[2] - w[1], w[4] - w[3]), length.out = 100)
  K <- .kfun(pp$x, pp$y, r, w, pp$area)
  out <- data.frame(r = r, K = K, K_theo = pi * r^2, L = sqrt(K / pi))
  if (nsim > 0) {
    .set_seed(seed)
    Ls <- vapply(seq_len(nsim), function(s) {
      sx <- runif(pp$n, w[1], w[2]); sy <- runif(pp$n, w[3], w[4])
      sqrt(.kfun(sx, sy, r, w, pp$area) / pi)
    }, numeric(length(r)))
    out$L_lo <- apply(Ls, 1, min)
    out$L_hi <- apply(Ls, 1, max)
  }
  structure(out, class = c("spat_ripley", "data.frame"), nsim = nsim, n = pp$n)
}

#' @rdname spatML-plots
#' @export
plot.spat_ripley <- function(x, ...) {
  d <- as.data.frame(unclass(x))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$r))
  if ("L_lo" %in% names(d)) {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$L_lo - .data$r,
                                               ymax = .data$L_hi - .data$r),
                                  fill = "grey85")
  }
  p + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    ggplot2::geom_line(ggplot2::aes(y = .data$L - .data$r), colour = "#B2182B",
                       linewidth = 0.9) +
    ggplot2::labs(title = "Ripley's L function",
                  subtitle = if ("L_lo" %in% names(d))
                    sprintf("Grey band: CSR envelope from %d simulations", attr(x, "nsim"))
                  else NULL,
                  x = "Distance r", y = "L(r) - r") +
    .theme_spat()
}

#' Clark-Evans nearest neighbour test
#'
#' Compares the mean nearest neighbour distance with its expectation under
#' complete spatial randomness. The ratio \eqn{R < 1} indicates clustering
#' and \eqn{R > 1} regularity.
#'
#' @param x A \code{spat_ppp} object (or input accepted by
#'   \code{\link{spat_ppp}}).
#' @param alternative \code{"two.sided"}, \code{"clustered"} or
#'   \code{"regular"}.
#' @return An object of class \code{htest}, with the nearest neighbour
#'   distances in element \code{nn}.
#' @details No edge correction is applied, so the test is slightly biased
#'   towards regularity for small patterns.
#' @references Clark, P. J. and Evans, F. C. (1954). Distance to nearest
#'   neighbor as a measure of spatial relationships in populations.
#'   \emph{Ecology}, 35, 445-453.
#' @examples
#' pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))
#' spat_nearest(pp)
#' @export
spat_nearest <- function(x, alternative = c("two.sided", "clustered", "regular")) {
  alternative <- match.arg(alternative)
  pp <- .as_ppp(x)
  d <- .dist_matrix(cbind(pp$x, pp$y))
  diag(d) <- Inf
  nn <- apply(d, 1, min)
  lam <- pp$intensity
  Ed <- 0.5 / sqrt(lam)
  se <- 0.26136 / sqrt(pp$n * lam)
  R <- mean(nn) / Ed
  z <- (mean(nn) - Ed) / se
  p <- switch(alternative, two.sided = 2 * pnorm(-abs(z)),
              clustered = pnorm(z), regular = pnorm(z, lower.tail = FALSE))
  structure(list(statistic = c(R = R), parameter = c(z = z), p.value = p,
                 estimate = c(mean_nn = mean(nn), expected_nn = Ed),
                 alternative = alternative,
                 method = "Clark-Evans test of complete spatial randomness",
                 data.name = sprintf("point pattern with %d points", pp$n),
                 nn = nn),
            class = "htest")
}
