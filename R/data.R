#' Sudden infant death syndrome in North Carolina counties
#'
#' Counts of live births and sudden infant death syndrome (SIDS) deaths in
#' the 100 counties of North Carolina for 1974-1978 and 1979-1984, a
#' classic dataset for disease mapping and areal spatial statistics.
#'
#' @format An \code{sf} object with 100 county polygons (CRS EPSG:32119,
#'   NAD83 / North Carolina, metres) and 10 variables:
#' \describe{
#'   \item{name}{County name.}
#'   \item{fips}{County FIPS code.}
#'   \item{BIR74}{Live births, 1974-78.}
#'   \item{SID74}{SIDS deaths, 1974-78.}
#'   \item{NWBIR74}{Non-white live births, 1974-78.}
#'   \item{nwprop74}{Proportion of non-white births, 1974-78.}
#'   \item{BIR79}{Live births, 1979-84.}
#'   \item{SID79}{SIDS deaths, 1979-84.}
#'   \item{NWBIR79}{Non-white live births, 1979-84.}
#'   \item{nwprop79}{Proportion of non-white births, 1979-84.}
#' }
#' @source Derived from the \code{nc.shp} file distributed with the
#'   \pkg{sf} package. Original data: Symons, M. J., Grimson, R. C. and
#'   Yuan, Y. C. (1983). Clustering of rare events. \emph{Biometrics}, 39,
#'   193-205; Cressie, N. (1993). \emph{Statistics for Spatial Data},
#'   Wiley.
#' @examples
#' spat_map(nc_sids, "SID74")
"nc_sids"

#' Heavy metal concentrations in the Meuse river floodplain
#'
#' Topsoil heavy metal concentrations and covariates at 155 locations in a
#' floodplain of the river Meuse near the village of Stein, the
#' Netherlands. A standard dataset for geostatistics and spatial machine
#' learning.
#'
#' @format An \code{sf} object with 155 points (CRS EPSG:28992,
#'   Amersfoort / RD New, metres) and 14 variables:
#' \describe{
#'   \item{x, y}{Easting and northing (m).}
#'   \item{cadmium}{Topsoil cadmium (ppm).}
#'   \item{copper}{Topsoil copper (ppm).}
#'   \item{lead}{Topsoil lead (ppm).}
#'   \item{zinc}{Topsoil zinc (ppm).}
#'   \item{elev}{Relative elevation above the local river bed (m).}
#'   \item{dist}{Distance to the river Meuse, normalised to [0, 1].}
#'   \item{om}{Organic matter (percent); two values missing.}
#'   \item{ffreq}{Flooding frequency class (1 = once in two years,
#'     2 = once in ten years, 3 = once in 50 years).}
#'   \item{soil}{Soil type (1 = calcareous weakly developed meadow soils,
#'     2 = non-calcareous weakly developed meadow soils, 3 = red brick
#'     soil).}
#'   \item{lime}{Lime class (0 = absent, 1 = present).}
#'   \item{landuse}{Land use class; one value missing.}
#'   \item{dist_m}{Distance to the river (m).}
#' }
#' @source Derived from the \code{meuse} data in the \pkg{sp} package.
#'   Rikken, M. G. J. and Van Rijn, R. P. G. (1993). \emph{Soil pollution
#'   with heavy metals}. MSc thesis, Utrecht University; Pebesma, E. J.
#'   (2004). Multivariable geostatistics in S: the gstat package.
#'   \emph{Computers and Geosciences}, 30, 683-691.
#' @seealso \code{\link{meuse_grid}}
#' @examples
#' spat_map(meuse_soil, "zinc")
"meuse_soil"

#' Prediction grid for the Meuse floodplain
#'
#' A regular 40 m grid of 3103 points covering the Meuse study area, with
#' covariates available everywhere, for mapping predictions.
#'
#' @format An \code{sf} object with 3103 points (CRS EPSG:28992) and
#'   variables \code{x}, \code{y}, \code{dist} (normalised distance to the
#'   river), \code{ffreq} (flooding frequency class) and \code{soil} (soil
#'   type), coded as in \code{\link{meuse_soil}}.
#' @source Derived from the \code{meuse.grid} data in the \pkg{sp} package.
#' @examples
#' nrow(meuse_grid)
"meuse_grid"

#' Locations of California redwood saplings
#'
#' Locations of 62 seedlings and saplings of California redwood trees in a
#' square sampling region, rescaled to the unit square. The pattern is
#' strongly clustered and is a classic example for point pattern analysis.
#'
#' @format A data frame with 62 rows and columns \code{x} and \code{y}
#'   (coordinates in the unit square \eqn{[0, 1] \times [0, 1]}).
#' @source Derived from the \code{redwood} data in the \pkg{spatstat.data}
#'   package (shifted to the unit square). Strauss, D. J. (1975). A model
#'   for clustering. \emph{Biometrika}, 62, 467-475; Ripley, B. D. (1977).
#'   Modelling spatial patterns. \emph{Journal of the Royal Statistical
#'   Society B}, 39, 172-212.
#' @examples
#' plot(spat_ppp(redwood_saplings, window = c(0, 1, 0, 1)))
"redwood_saplings"
