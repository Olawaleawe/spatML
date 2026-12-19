#' Exploratory spatial data analysis
#'
#' Computes descriptive statistics for numeric variables together with a
#' global Moran's I for each, giving a one-table overview of both the
#' distribution and the spatial structure of the data.
#'
#' @param x An \code{sf} object.
#' @param vars Optional character vector of numeric variables. Defaults to
#'   all numeric columns.
#' @param w A \code{spat_weights} object. If \code{NULL}, queen contiguity
#'   (polygons) or six nearest neighbours (points) with row standardisation
#'   is used.
#' @return A data frame of class \code{spat_explore} with one row per
#'   variable: \code{n}, \code{missing}, \code{mean}, \code{sd}, \code{min},
#'   \code{median}, \code{max}, \code{skewness}, \code{moran_I},
#'   \code{moran_p}.
#' @examples
#' spat_explore(meuse_soil, vars = c("zinc", "copper", "elev", "dist"))
#' @export
spat_explore <- function(x, vars = NULL, w = NULL) {
  if (!inherits(x, "sf")) stop("'x' must be an sf object.", call. = FALSE)
  d <- sf::st_drop_geometry(x)
  if (is.null(vars)) vars <- names(d)[vapply(d, is.numeric, logical(1))]
  if (length(vars) == 0) stop("no numeric variables to explore.", call. = FALSE)
  w <- .as_weights(w, x)
  rows <- lapply(vars, function(v) {
    z <- d[[v]]
    if (!is.numeric(z)) stop("variable '", v, "' is not numeric.", call. = FALSE)
    ok <- !is.na(z)
    zz <- z[ok]
    sk <- if (length(zz) > 2 && sd(zz) > 0) {
      mean((zz - mean(zz))^3) / mean((zz - mean(zz))^2)^1.5
    } else NA_real_
    mi <- if (all(ok) && sd(z) > 0) spat_moran(z, w, nsim = 0) else NULL
    data.frame(variable = v, n = sum(ok), missing = sum(!ok),
               mean = mean(zz), sd = sd(zz), min = min(zz),
               median = median(zz), max = max(zz), skewness = sk,
               moran_I = if (is.null(mi)) NA_real_ else mi$I,
               moran_p = if (is.null(mi)) NA_real_ else mi$p_value)
  })
  out <- do.call(rbind, rows)
  class(out) <- c("spat_explore", "data.frame")
  out
}

#' @export
print.spat_explore <- function(x, digits = 3, ...) {
  cat("<spatML exploratory summary>\n")
  y <- as.data.frame(unclass(x))
  num <- vapply(y, is.numeric, logical(1))
  y[num] <- lapply(y[num], function(v) signif(v, digits))
  y$sig <- .pstars(x$moran_p)
  print(y, row.names = FALSE)
  cat("Moran's I: randomisation p-value; ",
      "*** <0.001 ** <0.01 * <0.05 . <0.1\n", sep = "")
  invisible(x)
}

#' Publication-quality maps of spatial data
#'
#' Draws a choropleth map for polygons or a proportional colour map for
#' points using \pkg{ggplot2}. The returned object can be further
#' customised with standard \pkg{ggplot2} syntax.
#'
#' @param x An \code{sf} object.
#' @param var Name of the variable to map. If \code{NULL} only geometries
#'   are drawn.
#' @param title Optional plot title.
#' @param palette Viridis palette option (\code{"viridis"}, \code{"magma"},
#'   \code{"plasma"}, \code{"inferno"}, \code{"cividis"}, ...) or
#'   \code{"diverging"} for a blue-white-red scale centred at
#'   \code{midpoint}.
#' @param midpoint Centre of the diverging scale.
#' @param point_size Point size for point data.
#' @param legend Legend title; defaults to \code{var}.
#' @return A \code{ggplot} object.
#' @examples
#' spat_map(nc_sids, "SID74", title = "SIDS cases, 1974-78")
#' spat_map(meuse_soil, "zinc", palette = "magma")
#' @export
spat_map <- function(x, var = NULL, title = NULL, palette = "viridis",
                     midpoint = 0, point_size = 2, legend = var) {
  if (!inherits(x, "sf")) stop("'x' must be an sf object.", call. = FALSE)
  poly <- .is_polygonal(x)
  p <- ggplot2::ggplot(x)
  if (is.null(var)) {
    p <- p + ggplot2::geom_sf(fill = "grey90", colour = "grey40",
                              linewidth = 0.2)
  } else {
    if (!var %in% names(x)) stop("variable '", var, "' not found.", call. = FALSE)
    discrete <- !is.numeric(x[[var]])
    if (poly) {
      p <- p + ggplot2::geom_sf(ggplot2::aes(fill = .data[[var]]),
                                colour = "grey30", linewidth = 0.15)
    } else {
      p <- p + ggplot2::geom_sf(ggplot2::aes(colour = .data[[var]]),
                                size = point_size)
    }
    if (discrete) {
      sc <- ggplot2::scale_fill_viridis_d
      if (!poly) sc <- ggplot2::scale_colour_viridis_d
      p <- p + sc(name = legend, option = if (palette == "diverging") "viridis" else palette)
    } else if (identical(palette, "diverging")) {
      sc <- if (poly) ggplot2::scale_fill_gradient2 else ggplot2::scale_colour_gradient2
      p <- p + sc(name = legend, low = "#2166AC", mid = "white",
                  high = "#B2182B", midpoint = midpoint)
    } else {
      sc <- if (poly) ggplot2::scale_fill_viridis_c else ggplot2::scale_colour_viridis_c
      p <- p + sc(name = legend, option = palette)
    }
  }
  p + ggplot2::labs(title = title) + .theme_spat()
}

.theme_spat <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_line(colour = "grey92"),
                   plot.title = ggplot2::element_text(face = "bold"),
                   legend.position = "right")
}
