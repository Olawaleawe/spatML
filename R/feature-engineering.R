#' Spatial feature engineering for machine learning
#'
#' Adds features that let non-spatial learners (random forests, boosting,
#' linear models) exploit spatial structure: coordinates, oblique
#' (rotated) coordinates, spatially lagged covariates, distances to
#' reference features and local point density.
#'
#' @param x An \code{sf} object.
#' @param coords Logical; add \code{coord_x} and \code{coord_y}.
#' @param rotations Numeric vector of angles in degrees for oblique
#'   geographic coordinates \eqn{x\cos\theta + y\sin\theta} (Moller et al.
#'   2020), added as \code{coord_rot<angle>}.
#' @param lag_vars Character vector of numeric variables whose spatial lag
#'   is added as \code{lag_<var>}.
#' @param w A \code{spat_weights} object for the lags. Built automatically
#'   when \code{NULL}.
#' @param dist_to A named list of \code{sf} objects; for each, the distance
#'   from every observation to the nearest feature is added as
#'   \code{dist_<name>}.
#' @param density_radius Optional radius; the number of other observations
#'   within this distance is added as \code{local_density}.
#' @return \code{x} with the new feature columns appended.
#' @references Moller, A. B., Beucher, A. M., Pouladi, N. and Greve, M. H.
#'   (2020). Oblique geographic coordinates as covariates for digital soil
#'   mapping. \emph{SOIL}, 6, 269-289.
#' @examples
#' mf <- spat_features(meuse_soil, rotations = c(30, 60),
#'                     lag_vars = c("elev", "dist"), density_radius = 300)
#' names(mf)
#' @export
spat_features <- function(x, coords = TRUE, rotations = NULL, lag_vars = NULL,
                          w = NULL, dist_to = NULL, density_radius = NULL) {
  if (!inherits(x, "sf")) stop("'x' must be an sf object.", call. = FALSE)
  cc <- .coords(x)
  if (coords) {
    x$coord_x <- cc[, 1]
    x$coord_y <- cc[, 2]
  }
  for (a in rotations) {
    th <- a * pi / 180
    x[[paste0("coord_rot", a)]] <- cc[, 1] * cos(th) + cc[, 2] * sin(th)
  }
  if (length(lag_vars)) {
    w <- .as_weights(w, x)
    for (v in lag_vars) {
      if (anyNA(x[[v]])) stop("variable '", v, "' has missing values.", call. = FALSE)
      x[[paste0("lag_", v)]] <- spat_lag(x[[v]], w)
    }
  }
  if (length(dist_to)) {
    if (is.null(names(dist_to)) || any(names(dist_to) == "")) {
      stop("'dist_to' must be a named list of sf objects.", call. = FALSE)
    }
    for (nm in names(dist_to)) {
      tg <- sf::st_transform(dist_to[[nm]], sf::st_crs(x))
      dm <- sf::st_distance(x, tg)
      x[[paste0("dist_", nm)]] <- apply(matrix(as.numeric(dm), nrow(dm)), 1, min)
    }
  }
  if (!is.null(density_radius)) {
    D <- .dist_matrix(cc, cc, .is_longlat(x))
    x$local_density <- rowSums(D <= density_radius) - 1
  }
  x
}
