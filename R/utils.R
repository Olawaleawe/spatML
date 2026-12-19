#' @importFrom ggplot2 .data
#' @importFrom stats sd median var quantile pnorm qnorm qchisq ppois optim
#'   kmeans lm cor runif rnorm setNames na.omit model.frame model.response
#'   terms predict p.adjust kruskal.test coef lm.fit
#' @importFrom utils head
#' @importFrom sf st_geometry st_crs st_as_sf st_drop_geometry
NULL

utils::globalVariables("wt")

`%||%` <- function(a, b) if (is.null(a)) b else a

## Coordinates of observations: points directly, other geometries via
## a point guaranteed to lie on the surface.
.coords <- function(x) {
  if (inherits(x, "sf") || inherits(x, "sfc")) {
    g <- sf::st_geometry(x)
    gt <- unique(as.character(sf::st_geometry_type(g)))
    if (!all(gt %in% "POINT")) {
      g <- suppressWarnings(sf::st_point_on_surface(g))
    }
    cc <- sf::st_coordinates(g)[, 1:2, drop = FALSE]
    colnames(cc) <- c("x", "y")
    return(cc)
  }
  if (is.matrix(x) && ncol(x) >= 2) {
    cc <- x[, 1:2, drop = FALSE]
    colnames(cc) <- c("x", "y")
    return(cc)
  }
  if (is.data.frame(x) && all(c("x", "y") %in% names(x))) {
    return(cbind(x = x$x, y = x$y))
  }
  stop("cannot extract coordinates: supply an sf object, a two-column ",
       "matrix or a data frame with columns 'x' and 'y'.", call. = FALSE)
}

.is_longlat <- function(x) {
  if (inherits(x, c("sf", "sfc"))) {
    ll <- sf::st_is_longlat(x)
    return(isTRUE(ll))
  }
  FALSE
}

.is_polygonal <- function(x) {
  inherits(x, c("sf", "sfc")) &&
    any(grepl("POLYGON", as.character(sf::st_geometry_type(x))))
}

## Pairwise distances: Euclidean for projected coordinates, great circle
## (metres) for longitude/latitude.
.dist_matrix <- function(c1, c2 = c1, longlat = FALSE) {
  if (longlat) {
    rad <- pi / 180
    lat1 <- c1[, 2] * rad; lat2 <- c2[, 2] * rad
    dlat <- outer(lat1, lat2, "-")
    dlon <- outer(c1[, 1] * rad, c2[, 1] * rad, "-")
    a <- sin(dlat / 2)^2 + outer(cos(lat1), cos(lat2)) * sin(dlon / 2)^2
    return(2 * 6371008.8 * asin(pmin(1, sqrt(a))))
  }
  dx <- outer(c1[, 1], c2[, 1], "-")
  dy <- outer(c1[, 2], c2[, 2], "-")
  sqrt(dx^2 + dy^2)
}

## Resolve "x, var" into a numeric vector plus the parent sf (if any).
.resolve_var <- function(x, var = NULL, arg = "x") {
  if (is.numeric(x) && is.null(dim(x))) {
    return(list(value = as.numeric(x), parent = NULL))
  }
  if (is.data.frame(x)) {
    if (is.null(var)) {
      stop("'var' must name a column when '", arg, "' is a data frame.",
           call. = FALSE)
    }
    if (!var %in% names(x)) stop("column '", var, "' not found.", call. = FALSE)
    v <- x[[var]]
    if (!is.numeric(v)) stop("column '", var, "' must be numeric.", call. = FALSE)
    return(list(value = as.numeric(v), parent = x))
  }
  stop("'", arg, "' must be a numeric vector or an sf/data frame with 'var'.",
       call. = FALSE)
}

## Default weights for an sf object: queen contiguity for polygons,
## six nearest neighbours for points; row standardised.
.default_weights <- function(x) {
  if (!inherits(x, c("sf", "sfc"))) {
    stop("'w' must be supplied when the data have no geometry.", call. = FALSE)
  }
  if (.is_polygonal(x)) {
    nb <- spat_neighbors(x, type = "queen")
  } else {
    nb <- spat_neighbors(x, type = "knn", k = min(6L, nrow(.coords(x)) - 1L))
  }
  spat_weights(nb, style = "W")
}

.as_weights <- function(w, x = NULL) {
  if (is.null(w)) return(.default_weights(x))
  if (inherits(w, "spat_nb")) return(spat_weights(w))
  if (!inherits(w, "spat_weights")) {
    stop("'w' must be a 'spat_weights' object (see spat_weights()).",
         call. = FALSE)
  }
  w
}

## Triplet form (i, j, w) of a spat_weights object.
.triplets <- function(w) {
  n <- w$n
  i <- rep.int(seq_len(n), lengths(w$neighbours))
  j <- unlist(w$neighbours, use.names = FALSE)
  wt <- unlist(w$weights, use.names = FALSE)
  list(i = as.integer(i), j = as.integer(j), w = as.numeric(wt), n = n)
}

.lag_triplets <- function(tr, x) {
  out <- numeric(tr$n)
  if (length(tr$i) == 0) return(out)
  agg <- rowsum(tr$w * x[tr$j], tr$i, reorder = TRUE)
  out[as.integer(rownames(agg))] <- agg[, 1]
  out
}

.set_seed <- function(seed) {
  if (!is.null(seed)) set.seed(seed)
  invisible(seed)
}

.drop_geom <- function(x) {
  if (inherits(x, "sf")) sf::st_drop_geometry(x) else as.data.frame(x)
}

.fmt <- function(x, digits = 4) trimws(formatC(x, digits = digits, format = "g"))

.pstars <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**", ifelse(p < 0.05, "*",
                                              ifelse(p < 0.1, ".", "")))))
}
