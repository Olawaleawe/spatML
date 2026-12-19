#' Spatial local surrogate explanations (spatial LIME)
#'
#' Explains each prediction with a local, interpretable linear surrogate of
#' the model in the spirit of LIME (Ribeiro et al. 2016). Perturbed inputs
#' are drawn feature by feature from a reference distribution, weighted by
#' their similarity to the observation being explained, and a weighted
#' linear model of the predictions on the standardised feature differences
#' is fitted. In the spatial variant (\code{k_local} given) the reference
#' distribution is the set of training observations nearest in geographic
#' space, so perturbations stay realistic for that place and the surrogate
#' describes the model's behaviour locally both in feature space and in
#' geographic space.
#'
#' @param object A \code{spat_ml} object.
#' @param newdata Observations to explain (defaults to the training data).
#' @param n_samples Number of perturbations per observation.
#' @param k_local If given, perturbations are drawn from the \code{k_local}
#'   nearest training locations (spatial LIME); if \code{NULL}, from all
#'   training data (standard LIME).
#' @param kernel_width Width of the exponential similarity kernel on the
#'   standardised feature distance; defaults to \eqn{0.75\sqrt{p}}.
#' @param seed Optional random seed.
#' @return An object of class \code{c("spat_lime", "spat_explain")}: the
#'   \code{shap} element holds the local surrogate coefficients (change in
#'   prediction per standard deviation of a numeric feature, or for taking
#'   the observed level of a factor), so \code{summary()},
#'   \code{\link{spat_xai_map}} and \code{plot()} work as for Shapley
#'   values. \code{fidelity} is the weighted R-squared of each surrogate.
#' @references Ribeiro, M. T., Singh, S. and Guestrin, C. (2016). "Why
#'   should I trust you?" Explaining the predictions of any classifier.
#'   \emph{Proceedings of the 22nd ACM SIGKDD Conference}, 1135-1144.
#' @examples
#' m <- spat_ml(log(zinc) ~ elev + dist + ffreq, meuse_soil, "lm",
#'              validation = "none")
#' sl <- spat_lime(m, n_samples = 100, k_local = 40, seed = 1)
#' summary(sl)
#' spat_xai_map(sl, "dist")
#' @export
spat_lime <- function(object, newdata = NULL, n_samples = 300, k_local = NULL,
                      kernel_width = NULL, seed = NULL) {
  if (!inherits(object, "spat_ml")) stop("'object' must be a 'spat_ml'.", call. = FALSE)
  .set_seed(seed)
  X <- newdata %||% object$data
  vars <- object$predictors
  Xd <- .drop_geom(X)[, vars, drop = FALSE]
  Td <- .drop_geom(object$data)[, vars, drop = FALSE]
  n <- nrow(Xd); p <- length(vars); nt <- nrow(Td)
  isnum <- vapply(Td, is.numeric, logical(1))
  sds <- vapply(seq_len(p), function(k) if (isnum[k]) sd(Td[[k]]) else 1, numeric(1))
  sds[sds == 0] <- 1
  kw <- kernel_width %||% (0.75 * sqrt(p))
  nbr <- NULL
  if (!is.null(k_local)) {
    if (!inherits(X, "sf") || !inherits(object$data, "sf")) {
      stop("spatial LIME requires sf data with locations.", call. = FALSE)
    }
    k_local <- min(k_local, nt)
    Dl <- .dist_matrix(.coords(X), .coords(object$data), .is_longlat(X))
    nbr <- t(apply(Dl, 1, function(r) order(r)[seq_len(k_local)]))
  }
  pf <- function(dd) object$learner$predict(object$model, dd)
  coefs <- matrix(NA_real_, n, p, dimnames = list(NULL, vars))
  fid <- numeric(n)
  chunk <- max(1L, floor(1e5 / n_samples))
  for (s0 in split(seq_len(n), ceiling(seq_len(n) / chunk))) {
    m <- length(s0)
    xi <- rep(s0, each = n_samples)
    Z <- vector("list", p)
    for (k in seq_len(p)) {
      rows <- if (is.null(nbr)) sample.int(nt, m * n_samples, replace = TRUE)
              else nbr[cbind(xi, sample.int(k_local, m * n_samples, replace = TRUE))]
      Z[[k]] <- Td[[k]][rows]
    }
    names(Z) <- vars
    Zd <- data.frame(Z, check.names = FALSE, stringsAsFactors = FALSE)
    pr <- pf(Zd)
    for (a in seq_len(m)) {
      i <- s0[a]
      idx <- (a - 1) * n_samples + seq_len(n_samples)
      Fm <- vapply(seq_len(p), function(k) {
        if (isnum[k]) (Zd[[k]][idx] - Xd[[k]][i]) / sds[k]
        else as.numeric(as.character(Zd[[k]][idx]) == as.character(Xd[[k]][i]))
      }, numeric(n_samples))
      Fm <- matrix(Fm, n_samples, p)
      dist <- sqrt(rowSums(ifelse(matrix(isnum, n_samples, p, byrow = TRUE), Fm^2,
                                  1 - Fm)))
      wt <- exp(-dist^2 / kw^2)
      fit <- stats::lm.wfit(cbind(1, Fm), pr[idx], wt)
      cf <- fit$coefficients[-1]
      cf[is.na(cf)] <- 0
      coefs[i, ] <- cf
      yy <- pr[idx]; ybar <- sum(wt * yy) / sum(wt)
      fid[i] <- 1 - sum(wt * fit$residuals^2) / max(sum(wt * (yy - ybar)^2), 1e-12)
    }
  }
  structure(list(shap = as.data.frame(coefs), values = Xd, prediction = pf(Xd),
                 baseline = NA_real_, fidelity = fid,
                 geometry = if (inherits(X, c("sf", "sfc"))) sf::st_geometry(X) else NULL,
                 features = vars, complete = FALSE,
                 background = if (is.null(k_local)) "global"
                              else sprintf("local (%d nearest locations)", k_local),
                 measure = "Local effect", nsim = n_samples, algorithm = object$algorithm),
            class = c("spat_lime", "spat_explain"))
}

#' @export
print.spat_lime <- function(x, ...) {
  cat("<spatML local surrogate (LIME) explanation>\n")
  cat(sprintf("  Observations : %d\n", nrow(x$shap)))
  cat(sprintf("  Features     : %s\n", paste(x$features, collapse = ", ")))
  cat(sprintf("  Perturbations: %d per observation, reference %s\n", x$nsim, x$background))
  cat(sprintf("  Fidelity     : median weighted R2 of surrogates = %.3f\n",
              stats::median(x$fidelity)))
  cat("Coefficients: change in prediction per SD (numeric) or for the observed level (factor).\n")
  invisible(x)
}

#' Geographically varying feature importance
#'
#' Smooths the absolute contributions of an explanation over space with a
#' geographically weighted (bisquare, adaptive) kernel, giving each
#' location an importance score per feature and its locally dominant
#' feature. This turns a global importance ranking into a map of where
#' each predictor drives the model.
#'
#' @param explanation A \code{spat_explain} (or \code{spat_lime}) object
#'   computed on \code{sf} data.
#' @param k Number of nearest locations in each kernel.
#' @return An \code{sf} object of class \code{spat_local_importance} with
#'   one column \code{imp_<feature>} per feature, the share of local
#'   importance of each (\code{share_<feature>}) and the \code{dominant}
#'   feature.
#' @examples
#' m <- spat_ml(log(zinc) ~ elev + dist + ffreq, meuse_soil, "lm",
#'              validation = "none")
#' li <- spat_local_importance(spat_explain(m, nsim = 20, seed = 1), k = 30)
#' table(li$dominant)
#' plot(li)
#' @export
spat_local_importance <- function(explanation, k = 30) {
  if (!inherits(explanation, "spat_explain")) {
    stop("'explanation' must be a 'spat_explain' object.", call. = FALSE)
  }
  if (is.null(explanation$geometry)) stop("no locations stored in the explanation.",
                                          call. = FALSE)
  A <- abs(as.matrix(explanation$shap))
  g <- explanation$geometry
  cc <- .coords(sf::st_sf(id = seq_len(nrow(A)), geometry = g))
  n <- nrow(A); k <- min(k, n)
  D <- .dist_matrix(cc, cc, isTRUE(sf::st_is_longlat(g)))
  h <- apply(D, 1, function(r) sort(r)[k]) * (1 + 1e-9) + 1e-12
  Wm <- ifelse(D < h, (1 - (D / h)^2)^2, 0)
  L <- (Wm %*% A) / rowSums(Wm)
  colnames(L) <- paste0("imp_", colnames(A))
  S <- L / rowSums(L)
  colnames(S) <- paste0("share_", colnames(A))
  dom <- factor(colnames(A)[max.col(L, ties.method = "first")], levels = colnames(A))
  out <- sf::st_sf(data.frame(L, S, dominant = dom, check.names = FALSE), geometry = g)
  attr(out, "k") <- k
  attr(out, "measure") <- explanation$measure %||% "Shapley value"
  class(out) <- c("spat_local_importance", class(out))
  out
}

#' @rdname spatML-plots
#' @export
plot.spat_local_importance <- function(x, feature = NULL, ...) {
  y <- x; class(y) <- setdiff(class(y), "spat_local_importance")
  poly <- .is_polygonal(y)
  if (is.null(feature)) {
    p <- ggplot2::ggplot(y)
    p <- if (poly) p + ggplot2::geom_sf(ggplot2::aes(fill = .data$dominant), colour = "grey40",
                                        linewidth = 0.1) +
      ggplot2::scale_fill_viridis_d(name = "Dominant\nfeature", end = 0.9)
    else p + ggplot2::geom_sf(ggplot2::aes(colour = .data$dominant), size = 2) +
      ggplot2::scale_colour_viridis_d(name = "Dominant\nfeature", end = 0.9)
    return(p + ggplot2::labs(title = "Locally dominant feature",
                             subtitle = sprintf("Geographically weighted mean |%s|, k = %d",
                                                attr(x, "measure"), attr(x, "k"))) +
             .theme_spat())
  }
  col <- paste0("share_", feature)
  if (!col %in% names(y)) stop("feature '", feature, "' not found.", call. = FALSE)
  p <- ggplot2::ggplot(y)
  p <- if (poly) p + ggplot2::geom_sf(ggplot2::aes(fill = .data[[col]]), colour = "grey40",
                                      linewidth = 0.1) +
    ggplot2::scale_fill_viridis_c(name = "Share of\nlocal\nimportance", limits = c(0, 1))
  else p + ggplot2::geom_sf(ggplot2::aes(colour = .data[[col]]), size = 2) +
    ggplot2::scale_colour_viridis_c(name = "Share of\nlocal\nimportance", limits = c(0, 1))
  p + ggplot2::labs(title = sprintf("Local importance of %s", feature)) + .theme_spat()
}
