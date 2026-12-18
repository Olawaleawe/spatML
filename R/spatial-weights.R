#' Construct spatial neighbourhood structures
#'
#' Builds a list of neighbours for each observation using polygon
#' contiguity, k nearest neighbours or a distance band.
#'
#' @param x An \code{sf} object (polygons or points) or a two-column
#'   coordinate matrix (for \code{"knn"} and \code{"distance"}).
#' @param type One of \code{"queen"} (shared boundary point),
#'   \code{"rook"} (shared boundary edge), \code{"knn"} (k nearest
#'   neighbours) or \code{"distance"} (all observations within distance
#'   \code{d}).
#' @param k Number of neighbours for \code{type = "knn"}.
#' @param d Upper distance bound for \code{type = "distance"}, in CRS units
#'   (metres for geographic coordinates).
#' @param symmetric Logical; for \code{"knn"}, make the relation symmetric
#'   (if i is a neighbour of j then j is a neighbour of i).
#' @return An object of class \code{spat_nb}: a list with one integer
#'   vector of neighbour indices per observation, with attributes
#'   \code{type} and \code{coords}.
#' @details Contiguity is computed with \code{\link[sf]{st_relate}} using the
#'   DE-9IM patterns \code{"F***T****"} (queen) and \code{"F***1****"}
#'   (rook). For geographic coordinates, distances are great circle
#'   distances in metres. Observations without neighbours (islands) are
#'   reported with a warning and receive zero weights later.
#' @examples
#' nb <- spat_neighbors(nc_sids, type = "queen")
#' nb
#' nb_knn <- spat_neighbors(meuse_soil, type = "knn", k = 5)
#' @export
spat_neighbors <- function(x, type = c("queen", "rook", "knn", "distance"),
                           k = 4L, d = NULL, symmetric = FALSE) {
  type <- match.arg(type)
  cc <- .coords(x)
  n <- nrow(cc)
  longlat <- .is_longlat(x)
  if (type %in% c("queen", "rook")) {
    if (!.is_polygonal(x)) {
      stop("contiguity neighbours require polygon geometries; ",
           "use type = 'knn' or 'distance' for points.", call. = FALSE)
    }
    pat <- if (type == "queen") "F***T****" else "F***1****"
    rel <- sf::st_relate(x, x, pattern = pat)
    nb <- lapply(seq_len(n), function(i) sort(setdiff(as.integer(rel[[i]]), i)))
  } else {
    D <- .dist_matrix(cc, cc, longlat)
    diag(D) <- Inf
    if (type == "knn") {
      k <- as.integer(k)
      if (k < 1 || k >= n) stop("'k' must be between 1 and n - 1.", call. = FALSE)
      nb <- lapply(seq_len(n), function(i) sort(order(D[i, ])[seq_len(k)]))
      if (symmetric) {
        for (i in seq_len(n)) for (j in nb[[i]]) {
          if (!i %in% nb[[j]]) nb[[j]] <- sort(c(nb[[j]], i))
        }
      }
    } else {
      if (is.null(d) || d <= 0) stop("'d' must be a positive distance.", call. = FALSE)
      nb <- lapply(seq_len(n), function(i) which(D[i, ] <= d))
    }
  }
  nb <- lapply(nb, as.integer)
  structure(nb, class = "spat_nb", type = type, k = if (type == "knn") k else NULL,
            d = d, coords = cc)
}

#' @export
print.spat_nb <- function(x, ...) {
  card <- lengths(x)
  cat("<spatML neighbours>\n")
  cat(sprintf("  Type            : %s\n", attr(x, "type")))
  cat(sprintf("  Observations    : %d\n", length(x)))
  cat(sprintf("  Links           : %d\n", sum(card)))
  cat(sprintf("  Avg. neighbours : %.2f (min %d, max %d)\n",
              mean(card), min(card), max(card)))
  if (any(card == 0)) cat(sprintf("  Islands         : %d\n", sum(card == 0)))
  invisible(x)
}

#' Spatial weights
#'
#' Converts a neighbourhood structure into a spatial weights object.
#'
#' @param nb A \code{spat_nb} object, or an \code{sf} object (in which case
#'   neighbours are built with \code{spat_neighbors(nb, ...)}).
#' @param style Weighting style: \code{"W"} row standardised (rows sum to
#'   one), \code{"B"} binary, or \code{"C"} globally standardised (all
#'   weights sum to n).
#' @param ... Passed to \code{\link{spat_neighbors}} when \code{nb} is an
#'   \code{sf} object.
#' @return An object of class \code{spat_weights}: a list with elements
#'   \code{neighbours}, \code{weights}, \code{style} and \code{n}.
#' @examples
#' w <- spat_weights(spat_neighbors(nc_sids))
#' w
#' w2 <- spat_weights(meuse_soil, type = "knn", k = 6)
#' @export
spat_weights <- function(nb, style = c("W", "B", "C"), ...) {
  style <- match.arg(style)
  if (inherits(nb, c("sf", "sfc"))) nb <- spat_neighbors(nb, ...)
  if (!inherits(nb, "spat_nb")) stop("'nb' must be a 'spat_nb' object.", call. = FALSE)
  card <- lengths(nb)
  n <- length(nb)
  if (any(card == 0)) {
    warning(sum(card == 0), " observation(s) without neighbours receive ",
            "zero weights.", call. = FALSE)
  }
  wts <- switch(style,
    W = lapply(card, function(k) if (k > 0) rep(1 / k, k) else numeric(0)),
    B = lapply(card, function(k) rep(1, k)),
    C = {
      tot <- sum(card)
      lapply(card, function(k) rep(n / tot, k))
    })
  structure(list(neighbours = unclass(nb), weights = wts, style = style, n = n,
                 type = attr(nb, "type")),
            class = "spat_weights")
}

#' @export
print.spat_weights <- function(x, ...) {
  card <- lengths(x$neighbours)
  cat("<spatML spatial weights>\n")
  cat(sprintf("  Neighbour type  : %s\n", x$type %||% "custom"))
  cat(sprintf("  Style           : %s\n", x$style))
  cat(sprintf("  Observations    : %d\n", x$n))
  cat(sprintf("  Non-zero links  : %d (%.2f%% of n^2)\n", sum(card),
              100 * sum(card) / x$n^2))
  cat(sprintf("  Sum of weights  : %.2f\n", sum(unlist(x$weights))))
  invisible(x)
}

#' @export
as.matrix.spat_weights <- function(x, ...) {
  m <- matrix(0, x$n, x$n)
  tr <- .triplets(x)
  m[cbind(tr$i, tr$j)] <- tr$w
  m
}

#' Spatially lagged variables
#'
#' Computes the spatial lag \eqn{Wx}, i.e. the weighted average (for
#' row-standardised weights) of each observation's neighbours.
#'
#' @param x A numeric vector, or an \code{sf}/data frame with \code{var}.
#' @param w A \code{spat_weights} object (default weights are built for
#'   \code{sf} input when \code{NULL}).
#' @param var Column name when \code{x} is a data frame.
#' @return A numeric vector of spatially lagged values.
#' @examples
#' w <- spat_weights(spat_neighbors(nc_sids))
#' head(spat_lag(nc_sids, w, var = "SID74"))
#' @export
spat_lag <- function(x, w = NULL, var = NULL) {
  r <- .resolve_var(x, var)
  w <- .as_weights(w, r$parent)
  if (length(r$value) != w$n) stop("length of 'x' does not match 'w'.", call. = FALSE)
  .lag_triplets(.triplets(w), r$value)
}
