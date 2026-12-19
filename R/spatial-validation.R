#' Spatial cross-validation folds
#'
#' Partitions observations into folds that respect spatial structure.
#' Random splits leave nearby, autocorrelated observations on both sides of
#' the split and so overstate predictive performance; spatial blocking
#' evaluates the model on areas it has not seen.
#'
#' @param x An \code{sf} object or a two-column coordinate matrix.
#' @param k Number of folds.
#' @param method \code{"block"} (square spatial blocks assigned to folds),
#'   \code{"cluster"} (k-means clusters of coordinates, i.e. leave one
#'   spatial cluster out), \code{"environmental"} (k-means clusters of the
#'   standardised \code{covariates}, so that each fold represents a distinct
#'   part of predictor space) or \code{"random"}.
#' @param block_size Side length of square blocks for \code{"block"}, in
#'   CRS units. Defaults to a size that gives about \code{4k} blocks over the
#'   bounding box. A useful choice is the range of spatial autocorrelation
#'   of the residuals (see \code{\link{spat_varfit}}).
#' @param covariates For \code{method = "environmental"}: a data frame (or
#'   character vector of column names in \code{x}) of predictors. Factors
#'   are expanded to indicator columns.
#' @param seed Optional random seed.
#' @return An integer vector of fold labels with class \code{spat_folds}.
#' @references Roberts, D. R. et al. (2017). Cross-validation strategies
#'   for data with temporal, spatial, hierarchical, or phylogenetic
#'   structure. \emph{Ecography}, 40, 913-929.
#' @examples
#' f <- spat_folds(meuse_soil, k = 5, method = "block", seed = 1)
#' table(f)
#' plot(f)
#' fe <- spat_folds(meuse_soil, k = 4, method = "environmental",
#'                  covariates = c("elev", "dist", "soil"), seed = 1)
#' table(fe)
#' @export
spat_folds <- function(x, k = 5, method = c("block", "cluster", "environmental", "random"),
                       block_size = NULL, covariates = NULL, seed = NULL) {
  method <- match.arg(method)
  cc <- .coords(x)
  n <- nrow(cc)
  if (method == "environmental") {
    if (is.null(covariates)) stop("'covariates' are required for environmental blocking.",
                                  call. = FALSE)
    if (is.character(covariates)) covariates <- .drop_geom(x)[, covariates, drop = FALSE]
    E <- stats::model.matrix(~ ., data = as.data.frame(covariates))[, -1, drop = FALSE]
    sds <- apply(E, 2, sd); sds[sds == 0] <- 1
    cc_env <- scale(E, colMeans(E), sds)
  }
  if (k < 2 || k > n) stop("'k' must be between 2 and n.", call. = FALSE)
  .set_seed(seed)
  folds <- switch(method,
    random = sample(rep_len(seq_len(k), n)),
    cluster = {
      km <- kmeans(cc, centers = k, nstart = 10, iter.max = 100)
      as.integer(km$cluster)
    },
    environmental = {
      km <- kmeans(cc_env, centers = k, nstart = 10, iter.max = 100)
      as.integer(km$cluster)
    },
    block = {
      rx <- range(cc[, 1]); ry <- range(cc[, 2])
      if (is.null(block_size)) {
        block_size <- sqrt(diff(rx) * diff(ry) / (4 * k))
        if (!is.finite(block_size) || block_size <= 0) {
          block_size <- max(diff(rx), diff(ry)) / (4 * k)
        }
      }
      bid <- paste(floor((cc[, 1] - rx[1]) / block_size),
                   floor((cc[, 2] - ry[1]) / block_size))
      ub <- unique(bid)
      if (length(ub) < k) {
        stop("only ", length(ub), " non-empty blocks for k = ", k,
             "; use a smaller 'block_size'.", call. = FALSE)
      }
      cnt <- table(bid)[ub]
      ord <- sample(seq_along(ub))
      load <- numeric(k); assign <- integer(length(ub))
      for (b in ord) {
        cand <- which(load == min(load))
        f <- if (length(cand) > 1) sample(cand, 1) else cand
        assign[b] <- f
        load[f] <- load[f] + cnt[[b]]
      }
      assign[match(bid, ub)]
    })
  structure(as.integer(folds), class = "spat_folds", method = method, k = k,
            block_size = if (method == "block") block_size else NULL,
            coords = cc)
}

#' @export
print.spat_folds <- function(x, ...) {
  cat("<spatML cross-validation folds>\n")
  cat(sprintf("  Method : %s%s\n", attr(x, "method"),
              if (!is.null(attr(x, "block_size")))
                sprintf(" (block size %s)", .fmt(attr(x, "block_size"))) else ""))
  tb <- table(as.integer(x))
  cat("  Fold sizes:", paste(sprintf("%s=%d", names(tb), as.integer(tb)),
                             collapse = ", "), "\n")
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_folds <- function(x, ...) {
  cc <- attr(x, "coords")
  d <- data.frame(x = cc[, 1], y = cc[, 2], fold = factor(as.integer(x)))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$fold)) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_viridis_d(name = "Fold", option = "viridis", end = 0.95) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = "Cross-validation folds",
                  subtitle = sprintf("Method: %s", attr(x, "method")),
                  x = NULL, y = NULL) +
    .theme_spat()
}
