#' Global Moran's I test for spatial autocorrelation
#'
#' Computes Moran's I with its analytical expectation and variance (under
#' the randomisation or normality assumption) and, optionally, a Monte
#' Carlo permutation test.
#'
#' @param x A numeric vector, or an \code{sf} object with \code{var}.
#' @param w A \code{spat_weights} object. Built automatically for \code{sf}
#'   input when \code{NULL}.
#' @param var Column name when \code{x} is an \code{sf} object.
#' @param nsim Number of random permutations for the Monte Carlo test
#'   (0 to skip).
#' @param alternative \code{"greater"} (positive autocorrelation),
#'   \code{"less"} or \code{"two.sided"}.
#' @param assumption \code{"randomisation"} or \code{"normality"} for the
#'   analytical variance.
#' @param seed Optional random seed for the permutation test.
#' @return An object of class \code{spat_moran} with elements \code{I},
#'   \code{expected}, \code{variance}, \code{z}, \code{p_value},
#'   \code{p_sim} (permutation p-value), \code{sim} (permuted statistics)
#'   and \code{n}.
#' @references Moran, P. A. P. (1950). Notes on continuous stochastic
#'   phenomena. \emph{Biometrika}, 37, 17-23. Cliff, A. D. and Ord, J. K.
#'   (1981). \emph{Spatial Processes}. Pion, London.
#' @examples
#' nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
#' mt <- spat_moran(nc_sids, var = "rate74", nsim = 199, seed = 1)
#' mt
#' plot(mt)
#' @export
spat_moran <- function(x, w = NULL, var = NULL, nsim = 999,
                       alternative = c("greater", "less", "two.sided"),
                       assumption = c("randomisation", "normality"),
                       seed = NULL) {
  alternative <- match.arg(alternative)
  assumption <- match.arg(assumption)
  r <- .resolve_var(x, var)
  w <- .as_weights(w, r$parent)
  z0 <- r$value
  n <- length(z0)
  if (n != w$n) stop("length of 'x' does not match 'w'.", call. = FALSE)
  if (anyNA(z0)) stop("missing values are not allowed.", call. = FALSE)
  tr <- .triplets(w)
  z <- z0 - mean(z0)
  S0 <- sum(tr$w)
  stat <- function(zz) (n / S0) * sum(zz * .lag_triplets(tr, zz)) / sum(zz^2)
  I <- stat(z)
  EI <- -1 / (n - 1)
  key <- paste(tr$i, tr$j)
  rev_idx <- match(paste(tr$j, tr$i), key)
  w_rev <- ifelse(is.na(rev_idx), 0, tr$w[rev_idx])
  S1 <- 0.5 * (sum((tr$w + w_rev)^2) + sum(tr$w[is.na(rev_idx)]^2))
  rs <- numeric(n); cs <- numeric(n)
  rs[sort(unique(tr$i))] <- rowsum(tr$w, tr$i)[, 1]
  cs[sort(unique(tr$j))] <- rowsum(tr$w, tr$j)[, 1]
  S2 <- sum((rs + cs)^2)
  if (assumption == "normality") {
    VI <- (n^2 * S1 - n * S2 + 3 * S0^2) / ((n^2 - 1) * S0^2) - EI^2
  } else {
    b2 <- n * sum(z^4) / sum(z^2)^2
    VI <- (n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2) -
             b2 * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)) /
      ((n - 1) * (n - 2) * (n - 3) * S0^2) - EI^2
  }
  zstat <- (I - EI) / sqrt(VI)
  p <- switch(alternative,
              greater = pnorm(zstat, lower.tail = FALSE),
              less = pnorm(zstat),
              two.sided = 2 * pnorm(-abs(zstat)))
  sim <- NULL; p_sim <- NA_real_
  if (nsim > 0) {
    .set_seed(seed)
    sim <- vapply(seq_len(nsim), function(s) stat(sample(z)), numeric(1))
    p_sim <- switch(alternative,
                    greater = (1 + sum(sim >= I)) / (nsim + 1),
                    less = (1 + sum(sim <= I)) / (nsim + 1),
                    two.sided = min(1, 2 * (1 + min(sum(sim >= I), sum(sim <= I))) /
                                      (nsim + 1)))
  }
  structure(list(I = I, expected = EI, variance = VI, z = zstat, p_value = p,
                 p_sim = p_sim, sim = sim, nsim = nsim, n = n,
                 alternative = alternative, assumption = assumption,
                 var = var %||% deparse(substitute(x))),
            class = "spat_moran")
}

#' @export
print.spat_moran <- function(x, ...) {
  cat("<Global Moran's I>\n")
  cat(sprintf("  Variable      : %s (n = %d)\n", x$var, x$n))
  cat(sprintf("  Moran's I     : %.4f   E[I] = %.4f   Var[I] = %.6f\n",
              x$I, x$expected, x$variance))
  cat(sprintf("  z (%s) = %.3f, p = %s (%s)\n", x$assumption, x$z,
              format.pval(x$p_value, digits = 4), x$alternative))
  if (x$nsim > 0) {
    cat(sprintf("  Permutation test: p = %s (%d simulations)\n",
                format.pval(x$p_sim, digits = 4), x$nsim))
  }
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_moran <- function(x, ...) {
  if (is.null(x$sim)) stop("no permutations stored; rerun with nsim > 0.", call. = FALSE)
  d <- data.frame(I = x$sim)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$I)) +
    ggplot2::geom_histogram(bins = 30, fill = "grey75", colour = "white") +
    ggplot2::geom_vline(xintercept = x$I, colour = "#B2182B", linewidth = 1) +
    ggplot2::labs(title = "Moran's I: permutation distribution",
                  subtitle = sprintf("Observed I = %.3f, pseudo p = %s",
                                     x$I, format.pval(x$p_sim, digits = 3)),
                  x = "Moran's I under spatial randomness", y = "Count") +
    .theme_spat()
}

#' Moran scatterplot
#'
#' Plots standardised values against their spatial lag. The slope of the
#' regression line equals Moran's I for row-standardised weights.
#'
#' @inheritParams spat_moran
#' @return A \code{ggplot} object.
#' @examples
#' nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
#' spat_moran_plot(nc_sids, var = "rate74")
#' @export
spat_moran_plot <- function(x, w = NULL, var = NULL) {
  r <- .resolve_var(x, var)
  w <- .as_weights(w, r$parent)
  z <- (r$value - mean(r$value)) / sd(r$value)
  d <- data.frame(z = z, lag = .lag_triplets(.triplets(w), z))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$z, y = .data$lag)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
    ggplot2::geom_point(alpha = 0.7, colour = "#2C7BB6") +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                         colour = "#B2182B") +
    ggplot2::labs(title = "Moran scatterplot",
                  x = paste("Standardised", var %||% "x"),
                  y = "Spatial lag") +
    .theme_spat()
}

#' Local Moran's I (LISA) and spatial clusters
#'
#' Computes Anselin's local Moran statistic for every observation with
#' analytical and conditional permutation inference, and classifies
#' significant observations as High-High, Low-Low, High-Low or Low-High
#' clusters and outliers.
#'
#' @inheritParams spat_moran
#' @param nsim Number of conditional permutations (0 for analytical
#'   inference only).
#' @param alpha Significance level for cluster classification.
#' @param p_adjust Multiple testing adjustment passed to
#'   \code{\link[stats]{p.adjust}} (e.g. \code{"fdr"}, \code{"bonferroni"}).
#' @param variance Analytical moments under \code{"total"} randomisation
#'   (Anselin 1995) or \code{"conditional"} randomisation (Sokal et al.
#'   1998), which holds \eqn{z_i} fixed.
#' @return A data frame (or the input \code{sf} object with added columns)
#'   with \code{Ii}, \code{E_Ii}, \code{Var_Ii}, \code{Z_Ii},
#'   \code{p_value} (analytical, two-sided), \code{p_sim} (folded
#'   permutation pseudo p-value), \code{quadrant} and \code{cluster}.
#'   The class \code{spat_local} is added for plotting.
#' @references Anselin, L. (1995). Local indicators of spatial association:
#'   LISA. \emph{Geographical Analysis}, 27, 93-115. Sokal, R. R., Oden,
#'   N. L. and Thomson, B. A. (1998). Local spatial autocorrelation in a
#'   biological model. \emph{Geographical Analysis}, 30, 331-354.
#' @examples
#' nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
#' lisa <- spat_local(nc_sids, var = "rate74", nsim = 199, seed = 42)
#' table(lisa$cluster)
#' plot(lisa)
#' @export
spat_local <- function(x, w = NULL, var = NULL, nsim = 499, alpha = 0.05,
                       p_adjust = "none", variance = c("total", "conditional"),
                       seed = NULL) {
  variance <- match.arg(variance)
  r <- .resolve_var(x, var)
  w <- .as_weights(w, r$parent)
  n <- length(r$value)
  if (n != w$n) stop("length of 'x' does not match 'w'.", call. = FALSE)
  if (anyNA(r$value)) stop("missing values are not allowed.", call. = FALSE)
  z <- r$value - mean(r$value)
  m2 <- sum(z^2) / n
  tr <- .triplets(w)
  lag <- .lag_triplets(tr, z)
  Ii <- z / m2 * lag
  wi <- vapply(w$weights, sum, numeric(1))
  wi2 <- vapply(w$weights, function(v) sum(v^2), numeric(1))
  b2 <- (sum(z^4) / n) / m2^2
  if (variance == "total") {
    EIi <- -wi / (n - 1)
    VIi <- wi2 * (n - b2) / (n - 1) + (wi^2 - wi2) * (2 * b2 - n) /
      ((n - 1) * (n - 2)) - EIi^2
  } else {
    EIi <- -(z^2 * wi) / ((n - 1) * m2)
    VIi <- (z / m2)^2 * (n / (n - 2)) * (wi2 - wi^2 / (n - 1)) *
      (m2 - z^2 / (n - 1))
  }
  ZIi <- (Ii - EIi) / sqrt(VIi)
  p <- 2 * pnorm(-abs(ZIi))
  p_sim <- rep(NA_real_, n)
  if (nsim > 0) {
    .set_seed(seed)
    for (i in seq_len(n)) {
      nbi <- w$neighbours[[i]]
      ki <- length(nbi)
      if (ki == 0) next
      pool <- z[-i]
      sims <- vapply(seq_len(nsim), function(s) {
        sum(w$weights[[i]] * sample(pool, ki))
      }, numeric(1)) * z[i] / m2
      ge <- sum(sims >= Ii[i]); le <- sum(sims <= Ii[i])
      p_sim[i] <- (min(ge, le) + 1) / (nsim + 1)
    }
  }
  p_use <- if (nsim > 0) p_sim else p
  p_use <- p.adjust(p_use, method = p_adjust)
  quad <- ifelse(z >= 0 & lag >= 0, "High-High",
          ifelse(z < 0 & lag < 0, "Low-Low",
          ifelse(z >= 0 & lag < 0, "High-Low", "Low-High")))
  cl <- ifelse(!is.na(p_use) & p_use < alpha, quad, "Not significant")
  cl <- factor(cl, levels = c("High-High", "Low-Low", "High-Low", "Low-High",
                              "Not significant"))
  res <- data.frame(Ii = Ii, E_Ii = EIi, Var_Ii = VIi, Z_Ii = ZIi,
                    p_value = p, p_sim = p_sim, p_used = p_use,
                    quadrant = quad, cluster = cl)
  out <- if (!is.null(r$parent)) cbind(r$parent, res) else res
  if (inherits(r$parent, "sf")) out <- sf::st_as_sf(out)
  attr(out, "lisa_info") <- list(alpha = alpha, nsim = nsim, p_adjust = p_adjust,
                                 var = var)
  class(out) <- c("spat_local", class(out))
  out
}

#' @rdname spatML-plots
#' @export
plot.spat_local <- function(x, ...) {
  if (!inherits(x, "sf")) stop("mapping requires sf input to spat_local().",
                               call. = FALSE)
  cols <- c("High-High" = "#D7191C", "Low-Low" = "#2C7BB6",
            "High-Low" = "#FDAE61", "Low-High" = "#ABD9E9",
            "Not significant" = "grey92")
  info <- attr(x, "lisa_info")
  y <- x
  class(y) <- setdiff(class(y), "spat_local")
  p <- ggplot2::ggplot(y)
  if (.is_polygonal(y)) {
    p <- p + ggplot2::geom_sf(ggplot2::aes(fill = .data$cluster),
                              colour = "grey40", linewidth = 0.15) +
      ggplot2::scale_fill_manual(values = cols, drop = FALSE, name = "LISA")
  } else {
    p <- p + ggplot2::geom_sf(ggplot2::aes(colour = .data$cluster), size = 2) +
      ggplot2::scale_colour_manual(values = cols, drop = FALSE, name = "LISA")
  }
  p + ggplot2::labs(title = "Local Moran's I cluster map",
                    subtitle = sprintf("%s; alpha = %s%s", info$var %||% "",
                                       info$alpha,
                                       if (info$p_adjust != "none")
                                         paste0(", ", info$p_adjust, " adjusted")
                                       else "")) +
    .theme_spat()
}

#' Getis-Ord Gi and Gi* hot spot statistics
#'
#' Computes the Getis-Ord local G statistic as a standard normal z-score
#' and classifies hot and cold spots at the 90, 95 and 99 percent levels.
#'
#' @inheritParams spat_moran
#' @param star Logical; if \code{TRUE} (default) compute Gi*, which
#'   includes each observation in its own neighbourhood.
#' @param p_adjust Multiple testing adjustment passed to
#'   \code{\link[stats]{p.adjust}}.
#' @return A data frame (or the input \code{sf} object with added columns)
#'   with \code{Gi_z}, \code{p_value} and \code{hotspot}, of class
#'   \code{spat_getis}.
#' @references Ord, J. K. and Getis, A. (1995). Local spatial
#'   autocorrelation statistics: distributional issues and an application.
#'   \emph{Geographical Analysis}, 27, 286-306.
#' @examples
#' hs <- spat_getis(meuse_soil, var = "zinc")
#' table(hs$hotspot)
#' plot(hs)
#' @export
spat_getis <- function(x, w = NULL, var = NULL, star = TRUE, p_adjust = "none") {
  r <- .resolve_var(x, var)
  w <- .as_weights(w, r$parent)
  xx <- r$value
  n <- length(xx)
  if (n != w$n) stop("length of 'x' does not match 'w'.", call. = FALSE)
  if (anyNA(xx)) stop("missing values are not allowed.", call. = FALSE)
  nb <- w$neighbours
  if (star) {
    nb <- lapply(seq_len(n), function(i) sort(unique(c(i, nb[[i]]))))
    wts <- switch(w$style,
                  W = lapply(lengths(nb), function(k) rep(1 / k, k)),
                  lapply(lengths(nb), function(k) rep(1, k)))
  } else {
    wts <- w$weights
  }
  Gz <- vapply(seq_len(n), function(i) {
    if (star) { xs <- xx; nn <- n } else { xs <- xx[-i]; nn <- n - 1 }
    xbar <- mean(xs)
    s <- sqrt(sum(xs^2) / nn - xbar^2)
    wi <- wts[[i]]
    if (length(wi) == 0) return(NA_real_)
    Wi <- sum(wi); S1i <- sum(wi^2)
    num <- sum(wi * xx[nb[[i]]]) - xbar * Wi
    den <- s * sqrt((nn * S1i - Wi^2) / (nn - 1))
    num / den
  }, numeric(1))
  p <- p.adjust(2 * pnorm(-abs(Gz)), method = p_adjust)
  hs <- ifelse(is.na(Gz), "Not significant",
        ifelse(Gz > 0 & p < 0.01, "Hot spot (99%)",
        ifelse(Gz > 0 & p < 0.05, "Hot spot (95%)",
        ifelse(Gz > 0 & p < 0.10, "Hot spot (90%)",
        ifelse(Gz < 0 & p < 0.01, "Cold spot (99%)",
        ifelse(Gz < 0 & p < 0.05, "Cold spot (95%)",
        ifelse(Gz < 0 & p < 0.10, "Cold spot (90%)", "Not significant")))))))
  lev <- c("Hot spot (99%)", "Hot spot (95%)", "Hot spot (90%)",
           "Not significant", "Cold spot (90%)", "Cold spot (95%)",
           "Cold spot (99%)")
  res <- data.frame(Gi_z = Gz, p_value = p, hotspot = factor(hs, levels = lev))
  out <- if (!is.null(r$parent)) cbind(r$parent, res) else res
  if (inherits(r$parent, "sf")) out <- sf::st_as_sf(out)
  attr(out, "getis_info") <- list(star = star, var = var)
  class(out) <- c("spat_getis", class(out))
  out
}

#' @rdname spatML-plots
#' @export
plot.spat_getis <- function(x, ...) {
  if (!inherits(x, "sf")) stop("mapping requires sf input to spat_getis().",
                               call. = FALSE)
  cols <- c("Hot spot (99%)" = "#B2182B", "Hot spot (95%)" = "#EF8A62",
            "Hot spot (90%)" = "#FDDBC7", "Not significant" = "grey92",
            "Cold spot (90%)" = "#D1E5F0", "Cold spot (95%)" = "#67A9CF",
            "Cold spot (99%)" = "#2166AC")
  y <- x
  class(y) <- setdiff(class(y), "spat_getis")
  info <- attr(x, "getis_info")
  p <- ggplot2::ggplot(y)
  if (.is_polygonal(y)) {
    p <- p + ggplot2::geom_sf(ggplot2::aes(fill = .data$hotspot),
                              colour = "grey40", linewidth = 0.15) +
      ggplot2::scale_fill_manual(values = cols, drop = FALSE, name = NULL)
  } else {
    p <- p + ggplot2::geom_sf(ggplot2::aes(colour = .data$hotspot), size = 2) +
      ggplot2::scale_colour_manual(values = cols, drop = FALSE, name = NULL)
  }
  p + ggplot2::labs(title = sprintf("Getis-Ord %s hot spot map",
                                    if (info$star) "Gi*" else "Gi"),
                    subtitle = info$var) +
    .theme_spat()
}
