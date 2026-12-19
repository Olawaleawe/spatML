#' Import and prepare spatial data
#'
#' A single entry point that turns a file, a data frame with coordinate
#' columns or an existing \code{sf} object into an \code{sf} object ready for
#' analysis with \pkg{spatML}.
#'
#' @param x A path to a spatial file readable by \code{\link[sf]{st_read}}
#'   (shapefile, GeoPackage, GeoJSON, ...), a data frame, or an \code{sf}
#'   object.
#' @param coords For data frames, a character vector of length two giving
#'   the names of the x (longitude) and y (latitude) columns.
#' @param crs Coordinate reference system assigned when the input has none
#'   (an EPSG code or any value accepted by \code{\link[sf]{st_crs}}).
#' @param transform Optional target CRS; when given the data are projected
#'   with \code{\link[sf]{st_transform}}.
#' @param make_valid Logical; repair invalid geometries with
#'   \code{\link[sf]{st_make_valid}}.
#' @param ... Further arguments passed to \code{\link[sf]{st_read}}.
#'
#' @return An \code{sf} object.
#' @seealso \code{\link{spat_check}}, \code{\link{spat_crs}}
#' @examples
#' df <- data.frame(lon = c(3.38, 3.90, 7.49), lat = c(6.52, 7.38, 9.06),
#'                  city = c("Lagos", "Ibadan", "Abuja"))
#' cities <- spat_data(df, coords = c("lon", "lat"), crs = 4326)
#' cities
#'
#' # Read a shapefile shipped with sf and project it
#' f <- system.file("shape/nc.shp", package = "sf")
#' nc <- spat_data(f, transform = 32119)
#' @export
spat_data <- function(x, coords = NULL, crs = NULL, transform = NULL,
                      make_valid = FALSE, ...) {
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) stop("file '", x, "' does not exist.", call. = FALSE)
    out <- sf::st_read(x, quiet = TRUE, ...)
  } else if (inherits(x, "sf")) {
    out <- x
  } else if (is.data.frame(x)) {
    if (is.null(coords)) {
      cand <- list(c("x", "y"), c("lon", "lat"), c("longitude", "latitude"),
                   c("long", "lat"), c("X", "Y"))
      hit <- Filter(function(cc) all(cc %in% names(x)), cand)
      if (length(hit) == 0) {
        stop("supply 'coords' naming the coordinate columns.", call. = FALSE)
      }
      coords <- hit[[1]]
    }
    if (!all(coords %in% names(x))) {
      stop("coordinate columns not found: ",
           paste(setdiff(coords, names(x)), collapse = ", "), call. = FALSE)
    }
    if (anyNA(x[, coords])) {
      warning("dropping ", sum(!stats::complete.cases(x[, coords])),
              " rows with missing coordinates.", call. = FALSE)
      x <- x[stats::complete.cases(x[, coords]), , drop = FALSE]
    }
    out <- sf::st_as_sf(x, coords = coords, remove = FALSE,
                        crs = if (is.null(crs)) NA else crs)
  } else {
    stop("'x' must be a file path, a data frame or an sf object.",
         call. = FALSE)
  }
  if (!is.null(crs) && is.na(sf::st_crs(out))) sf::st_crs(out) <- crs
  if (make_valid) out <- sf::st_make_valid(out)
  if (!is.null(transform)) out <- sf::st_transform(out, transform)
  out
}

#' Assess the quality of a spatial dataset
#'
#' Runs a battery of checks that commonly cause problems in spatial
#' analysis: missing or geographic coordinate reference systems, empty or
#' invalid geometries, duplicated locations and missing attribute values.
#'
#' @param x An \code{sf} object.
#' @return An object of class \code{spat_check}: a list with the number of
#'   features, geometry types, CRS description, counts of problems, a table
#'   of missing values and a character vector of detected issues.
#' @examples
#' chk <- spat_check(meuse_soil)
#' chk
#' chk$missing
#' @export
spat_check <- function(x) {
  if (!inherits(x, "sf")) stop("'x' must be an sf object.", call. = FALSE)
  g <- sf::st_geometry(x)
  n <- length(g)
  types <- table(as.character(sf::st_geometry_type(g)))
  crs <- sf::st_crs(x)
  empty <- sum(sf::st_is_empty(g))
  invalid <- sum(!sf::st_is_valid(g), na.rm = TRUE)
  cc <- tryCatch(.coords(x[!sf::st_is_empty(g), ]), error = function(e) NULL)
  dups <- if (is.null(cc)) NA_integer_ else sum(duplicated(round(cc, 8)))
  miss <- spat_missing(x)
  issues <- character(0)
  if (is.na(crs)) issues <- c(issues, "no coordinate reference system set")
  if (isTRUE(sf::st_is_longlat(x))) {
    issues <- c(issues, paste("geographic (longitude/latitude) CRS:",
                              "consider projecting before distance-based analysis"))
  }
  if (empty > 0) issues <- c(issues, sprintf("%d empty geometries", empty))
  if (invalid > 0) issues <- c(issues, sprintf("%d invalid geometries", invalid))
  if (isTRUE(dups > 0)) issues <- c(issues, sprintf("%d duplicated locations", dups))
  if (any(miss$n_missing > 0)) {
    issues <- c(issues, sprintf("%d variables with missing values",
                                sum(miss$n_missing > 0)))
  }
  out <- list(n = n, geometry_types = types,
              crs = if (is.na(crs)) NA_character_ else crs$input,
              longlat = isTRUE(sf::st_is_longlat(x)),
              bbox = sf::st_bbox(x), n_empty = empty, n_invalid = invalid,
              n_duplicated = dups, missing = miss, issues = issues)
  class(out) <- "spat_check"
  out
}

#' @export
print.spat_check <- function(x, ...) {
  cat("<spatML data check>\n")
  cat(sprintf("  Features       : %d\n", x$n))
  cat(sprintf("  Geometry types : %s\n",
              paste(sprintf("%s (%d)", names(x$geometry_types),
                            as.integer(x$geometry_types)), collapse = ", ")))
  cat(sprintf("  CRS            : %s\n", ifelse(is.na(x$crs), "none", x$crs)))
  cat(sprintf("  Bounding box   : [%s]\n",
              paste(format(round(as.numeric(x$bbox), 4)), collapse = ", ")))
  if (length(x$issues) == 0) {
    cat("  No issues detected.\n")
  } else {
    cat("  Issues:\n")
    for (i in x$issues) cat("   - ", i, "\n", sep = "")
  }
  invisible(x)
}

#' Inspect or transform the coordinate reference system
#'
#' @param x An \code{sf} object.
#' @param to Optional target CRS (EPSG code, WKT or \code{crs} object). If
#'   \code{NULL} the current CRS is described.
#' @return If \code{to} is \code{NULL}, a list describing the CRS (name,
#'   EPSG code, whether it is geographic and its linear units); otherwise
#'   the transformed \code{sf} object.
#' @examples
#' spat_crs(nc_sids)
#' nc_ll <- spat_crs(nc_sids, to = 4326)
#' @export
spat_crs <- function(x, to = NULL) {
  if (!inherits(x, c("sf", "sfc"))) stop("'x' must be an sf object.", call. = FALSE)
  if (!is.null(to)) return(sf::st_transform(x, to))
  crs <- sf::st_crs(x)
  if (is.na(crs)) {
    return(list(name = NA_character_, epsg = NA_integer_, longlat = NA,
                units = NA_character_))
  }
  list(name = crs$Name, epsg = crs$epsg, longlat = isTRUE(sf::st_is_longlat(x)),
       units = crs$units_gdal)
}

#' Evaluate missing values in spatial data
#'
#' Tabulates missing values per variable and, optionally, tests whether
#' missingness is spatially clustered using Moran's I of the missingness
#' indicator. Spatially clustered missingness suggests data are not missing
#' completely at random.
#'
#' @param x An \code{sf} object or data frame.
#' @param vars Optional character vector of variables to examine.
#' @param w Optional \code{spat_weights} object. When supplied, Moran's I of
#'   the missingness indicator is reported for variables with missing data.
#' @return A data frame with columns \code{variable}, \code{n_missing},
#'   \code{pct_missing} and, if \code{w} is given, \code{moran_I} and
#'   \code{p_value}.
#' @examples
#' spat_missing(meuse_soil)
#' @export
spat_missing <- function(x, vars = NULL, w = NULL) {
  d <- .drop_geom(x)
  if (!is.null(vars)) d <- d[, vars, drop = FALSE]
  nm <- vapply(d, function(v) sum(is.na(v)), numeric(1))
  out <- data.frame(variable = names(d), n_missing = as.integer(nm),
                    pct_missing = round(100 * nm / nrow(d), 2),
                    row.names = NULL)
  if (!is.null(w)) {
    w <- .as_weights(w, x)
    out$moran_I <- NA_real_
    out$p_value <- NA_real_
    for (k in which(out$n_missing > 0 & out$n_missing < nrow(d))) {
      mt <- spat_moran(as.numeric(is.na(d[[k]])), w, nsim = 0)
      out$moran_I[k] <- mt$I
      out$p_value[k] <- mt$p_value
    }
  }
  out
}
