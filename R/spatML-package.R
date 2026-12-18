#' spatML: Spatial Statistics and Machine Learning
#'
#' From spatial statistics to explainable and responsible geospatial AI.
#' \pkg{spatML} provides a consistent \code{spat_*} interface organised in
#' eight components.
#'
#' @section 1. Spatial data management and exploration:
#' \code{\link{spat_data}}, \code{\link{spat_check}}, \code{\link{spat_crs}},
#' \code{\link{spat_missing}}, \code{\link{spat_explore}},
#' \code{\link{spat_map}}, \code{\link{spat_simulate}}.
#'
#' @section 2. Areal and lattice data analysis:
#' \code{\link{spat_neighbors}}, \code{\link{spat_weights}},
#' \code{\link{spat_lag}}, \code{\link{spat_moran}},
#' \code{\link{spat_moran_plot}}, \code{\link{spat_local}},
#' \code{\link{spat_getis}}, \code{\link{spat_disease}},
#' \code{\link{spat_smooth}}, \code{\link{spat_bym2}} (Bayesian BYM2,
#' Besag and iid disease mapping), \code{\link{spat_sar}} (spatial lag and
#' error regression), \code{\link{spat_gwr}} (geographically weighted
#' regression).
#'
#' @section 3. Geostatistical modelling:
#' \code{\link{spat_variogram}}, \code{\link{spat_varfit}},
#' \code{\link{spat_krige}}, \code{\link{spat_krige_cv}},
#' \code{\link{spat_grid}}, \code{\link{spat_mesh}} and
#' \code{\link{spat_spde}} (Matern models by the SPDE approach).
#'
#' @section 4. Spatial point pattern analysis:
#' \code{\link{spat_ppp}}, \code{\link{spat_kde}}, \code{\link{spat_ripley}},
#' \code{\link{spat_nearest}}, \code{\link{spat_ppm}}.
#'
#' @section 5. Spatial machine learning:
#' \code{\link{spat_learners}}, \code{\link{spat_features}},
#' \code{\link{spat_ml}}, \code{\link{predict.spat_ml}},
#' \code{\link{spat_ffs}}.
#'
#' @section 6. Explainable spatial AI:
#' \code{\link{spat_importance}}, \code{\link{spat_explain}} (Shapley
#' values with global or spatially local reference),
#' \code{\link{spat_lime}} (spatial local surrogates),
#' \code{\link{spat_local_importance}} (geographically varying importance),
#' \code{\link{spat_xai_map}}.
#'
#' @section 7. Spatial validation and model diagnostics:
#' \code{\link{spat_folds}}, \code{\link{spat_evaluate}},
#' \code{\link{spat_compare}}, \code{\link{spat_diagnostics}},
#' \code{\link{spat_fairness}}, \code{\link{spat_conformal}},
#' \code{\link{spat_aoa}}, \code{\link{spat_audit}}.
#'
#' @section 8. Publication-ready research and reporting:
#' \code{\link{spat_report}}, \code{\link{spat_reproducibility}}, and
#' \code{plot()} methods returning \pkg{ggplot2} objects
#' (\link{spatML-plots}).
#'
#' @section Demonstration data:
#' \code{\link{nc_sids}} (areal disease data), \code{\link{meuse_soil}} and
#' \code{\link{meuse_grid}} (geostatistical data), and
#' \code{\link{redwood_saplings}} (point pattern).
#'
#' @keywords internal
"_PACKAGE"
