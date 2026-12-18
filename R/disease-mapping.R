#' Disease mapping: standardised morbidity ratios and smoothed risks
#'
#' Computes expected counts by indirect standardisation, standardised
#' morbidity (or mortality) ratios with exact Poisson confidence intervals,
#' and empirical Bayes smoothed relative risks that stabilise estimates for
#' areas with small populations.
#'
#' @param x An \code{sf} object (or data frame) of areas.
#' @param observed Name of the column of observed counts.
#' @param expected Name of a column of expected counts. If \code{NULL},
#'   expected counts are computed from \code{population} using the overall
#'   rate.
#' @param population Name of the column holding the population at risk.
#' @param smooth Smoothing method: \code{"global"} (shrinkage towards the
#'   overall mean), \code{"local"} (shrinkage towards the neighbourhood
#'   mean, requires \code{w}), or \code{"none"}.
#' @param w A \code{spat_weights} object for local smoothing. Built
#'   automatically for \code{sf} input when \code{NULL}.
#' @param conf_level Confidence level for the exact Poisson interval.
#' @return The input with added columns \code{observed}, \code{expected},
#'   \code{smr}, \code{smr_lower}, \code{smr_upper}, \code{p_value}
#'   (two-sided exact Poisson test of SMR = 1), \code{eb_rr} (smoothed
#'   relative risk) and \code{shrinkage} (weight given to the raw SMR).
#'   The class \code{spat_disease} is added.
#' @references Marshall, R. J. (1991). Mapping disease and mortality rates
#'   using empirical Bayes estimators. \emph{Journal of the Royal Statistical
#'   Society C}, 40, 283-294. \doi{10.2307/2347593}
#' @examples
#' dm <- spat_disease(nc_sids, observed = "SID74", population = "BIR74")
#' summary(dm$smr)
#' summary(dm$eb_rr)
#' plot(dm)
#' @export
spat_disease <- function(x, observed, expected = NULL, population = NULL,
                         smooth = c("global", "local", "none"), w = NULL,
                         conf_level = 0.95) {
  smooth <- match.arg(smooth)
  d <- .drop_geom(x)
  O <- d[[observed]]
  if (is.null(O)) stop("column '", observed, "' not found.", call. = FALSE)
  if (any(O < 0, na.rm = TRUE)) stop("observed counts must be non-negative.", call. = FALSE)
  if (!is.null(expected)) {
    E <- d[[expected]]
  } else if (!is.null(population)) {
    P <- d[[population]]
    E <- P * sum(O) / sum(P)
  } else {
    stop("supply either 'expected' or 'population'.", call. = FALSE)
  }
  if (any(E <= 0)) stop("expected counts must be positive.", call. = FALSE)
  a <- 1 - conf_level
  smr <- O / E
  lo <- ifelse(O == 0, 0, qchisq(a / 2, 2 * O) / 2) / E
  hi <- qchisq(1 - a / 2, 2 * (O + 1)) / 2 / E
  pv <- vapply(seq_along(O), function(i) {
    pl <- ppois(O[i], E[i]); pu <- ppois(O[i] - 1, E[i], lower.tail = FALSE)
    min(1, 2 * min(pl, pu))
  }, numeric(1))
  eb <- if (smooth == "none") NULL else {
    if (smooth == "local") w <- .as_weights(w, x)
    spat_smooth(O, E, w = w, method = smooth)
  }
  res <- data.frame(observed = O, expected = E, smr = smr, smr_lower = lo,
                    smr_upper = hi, p_value = pv)
  if (!is.null(eb)) {
    res$eb_rr <- eb$rr
    res$shrinkage <- eb$shrinkage
  }
  drop <- intersect(names(res), names(d))
  if (length(drop)) x <- x[, setdiff(names(x), drop)]
  out <- cbind(x, res)
  if (inherits(x, "sf")) out <- sf::st_as_sf(out)
  attr(out, "disease_info") <- list(observed = observed, smooth = smooth,
                                    conf_level = conf_level)
  class(out) <- c("spat_disease", class(out))
  out
}

#' @rdname spatML-plots
#' @export
plot.spat_disease <- function(x, type = c("both", "smr", "eb"), ...) {
  type <- match.arg(type)
  if (!inherits(x, "sf")) stop("mapping requires sf input.", call. = FALSE)
  y <- x
  class(y) <- setdiff(class(y), "spat_disease")
  has_eb <- "eb_rr" %in% names(y)
  if (type == "eb" && !has_eb) stop("no smoothed estimates available.", call. = FALSE)
  if (type == "both" && !has_eb) type <- "smr"
  if (type == "both") {
    long <- rbind(
      sf::st_sf(estimate = "Raw SMR", value = y$smr, geometry = sf::st_geometry(y)),
      sf::st_sf(estimate = "Empirical Bayes RR", value = y$eb_rr,
                geometry = sf::st_geometry(y)))
    long$estimate <- factor(long$estimate, levels = c("Raw SMR", "Empirical Bayes RR"))
  } else {
    long <- sf::st_sf(estimate = if (type == "smr") "Raw SMR" else "Empirical Bayes RR",
                      value = if (type == "smr") y$smr else y$eb_rr,
                      geometry = sf::st_geometry(y))
  }
  ggplot2::ggplot(long) +
    ggplot2::geom_sf(ggplot2::aes(fill = .data$value), colour = "grey40",
                     linewidth = 0.1) +
    ggplot2::scale_fill_gradient2(name = "Relative\nrisk", low = "#2166AC",
                                  mid = "white", high = "#B2182B", midpoint = 1) +
    ggplot2::facet_wrap(~estimate, ncol = 1) +
    ggplot2::labs(title = "Disease map", subtitle = attr(x, "disease_info")$observed) +
    .theme_spat()
}

#' Empirical Bayes smoothing of relative risks
#'
#' Shrinks raw standardised ratios \eqn{O_i/E_i} towards a global or local
#' mean using the method-of-moments estimator of Marshall (1991). Areas
#' with small expected counts are shrunk most.
#'
#' @param observed Numeric vector of observed counts.
#' @param expected Numeric vector of expected counts (or populations at
#'   risk, in which case the result is a smoothed rate).
#' @param w A \code{spat_weights} object, required for \code{method =
#'   "local"}.
#' @param method \code{"global"} or \code{"local"}.
#' @return A list with \code{rr} (smoothed relative risk), \code{raw}
#'   (raw ratio), \code{shrinkage} (weight on the raw ratio, between 0 and
#'   1), \code{prior_mean} and \code{prior_var}.
#' @examples
#' eb <- spat_smooth(nc_sids$SID74, nc_sids$BIR74 * sum(nc_sids$SID74) /
#'                   sum(nc_sids$BIR74))
#' range(eb$raw); range(eb$rr)
#' @export
spat_smooth <- function(observed, expected, w = NULL,
                        method = c("global", "local")) {
  method <- match.arg(method)
  O <- as.numeric(observed); E <- as.numeric(expected)
  if (length(O) != length(E)) stop("'observed' and 'expected' differ in length.", call. = FALSE)
  r <- O / E
  mom <- function(idx) {
    b <- sum(O[idx]) / sum(E[idx])
    s2 <- sum(E[idx] * (r[idx] - b)^2) / sum(E[idx])
    a <- max(0, s2 - b / mean(E[idx]))
    c(b = b, a = a)
  }
  if (method == "global") {
    pr <- mom(seq_along(O))
    b <- rep(pr["b"], length(O)); a <- rep(pr["a"], length(O))
  } else {
    if (is.null(w)) stop("'w' is required for local smoothing.", call. = FALSE)
    w <- .as_weights(w)
    pr <- vapply(seq_along(O), function(i) mom(c(i, w$neighbours[[i]])),
                 numeric(2))
    b <- pr["b", ]; a <- pr["a", ]
  }
  shrink <- ifelse(a > 0, a / (a + b / E), 0)
  list(rr = b + shrink * (r - b), raw = r, shrinkage = shrink,
       prior_mean = unname(b), prior_var = unname(a))
}
