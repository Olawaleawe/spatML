#' Plot methods for spatML objects
#'
#' All \pkg{spatML} result objects have a \code{plot()} method that
#' returns a \pkg{ggplot2} object, so figures can be modified with the
#' usual \code{+} syntax (themes, labels, scales) and saved with
#' \code{\link[ggplot2]{ggsave}}.
#'
#' @param x An object produced by a \pkg{spatML} function.
#' @param type For \code{spat_disease}: \code{"both"}, \code{"smr"} or
#'   \code{"eb"}. For \code{spat_explain}: \code{"summary"} (Shapley
#'   summary plot) or \code{"dependence"}. For \code{spat_aoa}:
#'   \code{"aoa"} (inside/outside map) or \code{"di"} (dissimilarity
#'   index).
#' @param what For \code{spat_krige}: \code{"pred"} (predictions) or
#'   \code{"se"} (kriging standard errors).
#' @param points For \code{spat_kde}: overlay the points.
#' @param feature For \code{spat_explain} dependence plots: the feature to
#'   show (default: the most important). For \code{spat_local_importance}:
#'   a feature whose local share of importance is mapped (default: map the
#'   locally dominant feature).
#' @param terms For \code{spat_gwr}: coefficients to map (default: all
#'   except the intercept; several terms are standardised to a common
#'   scale).
#' @param metric For \code{spat_compare} and \code{spat_fairness}: the
#'   metric to display.
#' @param ... Unused.
#' @return A \code{ggplot} object.
#' @name spatML-plots
#' @examples
#' v <- spat_variogram(meuse_soil, log(zinc) ~ 1)
#' plot(spat_varfit(v, "spherical"))
#' plot(spat_disease(nc_sids, "SID74", population = "BIR74"), type = "eb")
NULL
