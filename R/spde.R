#' Triangular mesh for SPDE models
#'
#' Builds a regular triangulation covering the data locations with an outer
#' extension that keeps boundary effects of the SPDE approximation away
#' from the data, and computes the finite element matrices and the
#' projection matrix from mesh nodes to the observation locations.
#'
#' @param x An \code{sf} object of points (or two-column coordinate matrix).
#' @param max_edge Triangle edge length (mesh resolution) in CRS units.
#'   Defaults to 1/40 of the larger side of the bounding box. A good choice
#'   is a fifth or less of the expected spatial range.
#' @param offset Width of the outer extension. Defaults to 20\% of the larger
#'   side of the bounding box (at least one range is recommended).
#' @return An object of class \code{spat_mesh} with node coordinates
#'   (\code{loc}), triangles (\code{tv}), the lumped mass matrix \code{C},
#'   the stiffness matrix \code{G}, the grid geometry and the number of
#'   nodes.
#' @details The mesh is a structured right-triangle grid (each square cell
#'   split into two triangles). Finite element matrices use piecewise
#'   linear basis functions (Lindgren et al. 2011), with a lumped (diagonal)
#'   mass matrix. Irregular meshes refined around data are planned for a
#'   later release through the \pkg{fmesher} package.
#' @references Lindgren, F., Rue, H. and Lindstrom, J. (2011). An explicit link
#'   between Gaussian fields and Gaussian Markov random fields: the
#'   stochastic partial differential equation approach. \emph{Journal of the
#'   Royal Statistical Society B}, 73, 423-498.
#' @examples
#' mesh <- spat_mesh(meuse_soil, max_edge = 150)
#' mesh
#' plot(mesh)
#' @export
spat_mesh <- function(x, max_edge = NULL, offset = NULL) {
  cc <- .coords(x)
  rx <- range(cc[, 1]); ry <- range(cc[, 2])
  side <- max(diff(rx), diff(ry))
  max_edge <- max_edge %||% (side / 40)
  offset <- offset %||% (0.2 * side)
  x0 <- rx[1] - offset; y0 <- ry[1] - offset
  nx <- ceiling((diff(rx) + 2 * offset) / max_edge) + 1
  ny <- ceiling((diff(ry) + 2 * offset) / max_edge) + 1
  if (nx * ny > 40000) stop("mesh would have more than 40000 nodes; increase 'max_edge'.",
                            call. = FALSE)
  gx <- x0 + (seq_len(nx) - 1) * max_edge
  gy <- y0 + (seq_len(ny) - 1) * max_edge
  loc <- cbind(x = rep(gx, times = ny), y = rep(gy, each = nx))
  node <- function(i, j) (j - 1) * nx + i
  ii <- rep(seq_len(nx - 1), times = ny - 1); jj <- rep(seq_len(ny - 1), each = nx - 1)
  tv <- rbind(cbind(node(ii, jj), node(ii + 1, jj), node(ii, jj + 1)),
              cbind(node(ii + 1, jj + 1), node(ii, jj + 1), node(ii + 1, jj)))
  fem <- .fem_matrices(loc, tv)
  structure(list(loc = loc, tv = tv, n = nrow(loc), C = fem$C, G = fem$G,
                 grid = list(x0 = x0, y0 = y0, h = max_edge, nx = nx, ny = ny),
                 max_edge = max_edge, offset = offset,
                 crs = if (inherits(x, c("sf", "sfc"))) sf::st_crs(x) else NA,
                 data_coords = cc),
            class = "spat_mesh")
}

.fem_matrices <- function(loc, tv) {
  p1 <- loc[tv[, 1], , drop = FALSE]; p2 <- loc[tv[, 2], , drop = FALSE]
  p3 <- loc[tv[, 3], , drop = FALSE]
  area <- abs((p2[, 1] - p1[, 1]) * (p3[, 2] - p1[, 2]) -
                (p3[, 1] - p1[, 1]) * (p2[, 2] - p1[, 2])) / 2
  b <- cbind(p2[, 2] - p3[, 2], p3[, 2] - p1[, 2], p1[, 2] - p2[, 2])
  cvec <- cbind(p3[, 1] - p2[, 1], p1[, 1] - p3[, 1], p2[, 1] - p1[, 1])
  I <- J <- X <- vector("list", 9); k <- 0
  for (a in 1:3) for (bb in 1:3) {
    k <- k + 1
    I[[k]] <- tv[, a]; J[[k]] <- tv[, bb]
    X[[k]] <- (b[, a] * b[, bb] + cvec[, a] * cvec[, bb]) / (4 * area)
  }
  n <- nrow(loc)
  G <- Matrix::sparseMatrix(i = unlist(I), j = unlist(J), x = unlist(X), dims = c(n, n))
  cdiag <- numeric(n)
  for (a in 1:3) {
    cdiag <- cdiag + as.numeric(tapply(area / 3, factor(tv[, a], levels = seq_len(n)), sum,
                                       default = 0))
  }
  list(C = Matrix::Diagonal(n, cdiag), G = Matrix::forceSymmetric(G))
}

.mesh_A <- function(mesh, pts) {
  g <- mesh$grid
  u <- (pts[, 1] - g$x0) / g$h; v <- (pts[, 2] - g$y0) / g$h
  if (any(u < 0 | v < 0 | u > g$nx - 1 | v > g$ny - 1)) {
    stop("some locations fall outside the mesh; rebuild it with a larger 'offset'.",
         call. = FALSE)
  }
  i <- pmin(floor(u), g$nx - 2); j <- pmin(floor(v), g$ny - 2)
  fu <- u - i; fv <- v - j
  node <- function(a, b) b * g$nx + a + 1
  lower <- fu + fv <= 1
  n00 <- node(i, j); n10 <- node(i + 1, j); n01 <- node(i, j + 1); n11 <- node(i + 1, j + 1)
  w1 <- ifelse(lower, 1 - fu - fv, fu + fv - 1)
  w2 <- ifelse(lower, fu, 1 - fu)
  w3 <- ifelse(lower, fv, 1 - fv)
  a1 <- ifelse(lower, n00, n11); a2 <- ifelse(lower, n10, n01); a3 <- ifelse(lower, n01, n10)
  m <- nrow(pts)
  Matrix::sparseMatrix(i = rep(seq_len(m), 3), j = c(a1, a2, a3), x = c(w1, w2, w3),
                       dims = c(m, mesh$n))
}

#' @export
print.spat_mesh <- function(x, ...) {
  cat("<spatML SPDE mesh>\n")
  cat(sprintf("  Nodes     : %d\n", x$n))
  cat(sprintf("  Triangles : %d\n", nrow(x$tv)))
  cat(sprintf("  Max edge  : %s   Outer extension: %s\n", .fmt(x$max_edge), .fmt(x$offset)))
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_mesh <- function(x, ...) {
  tv <- x$tv; loc <- x$loc
  seg <- rbind(cbind(tv[, 1], tv[, 2]), cbind(tv[, 2], tv[, 3]), cbind(tv[, 3], tv[, 1]))
  seg <- unique(t(apply(seg, 1, sort)))
  d <- data.frame(x = loc[seg[, 1], 1], y = loc[seg[, 1], 2],
                  xend = loc[seg[, 2], 1], yend = loc[seg[, 2], 2])
  pts <- data.frame(x = x$data_coords[, 1], y = x$data_coords[, 2])
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = d, ggplot2::aes(x = .data$x, y = .data$y,
                                                 xend = .data$xend, yend = .data$yend),
                          colour = "grey70", linewidth = 0.15) +
    ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$x, y = .data$y),
                        colour = "#B2182B", size = 1) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = "SPDE mesh", subtitle = sprintf("%d nodes, max edge %s",
                                                          x$n, .fmt(x$max_edge)),
                  x = NULL, y = NULL) +
    .theme_spat()
}

.spde_Q <- function(mesh, range, sigma, GCG) {
  kappa <- sqrt(8) / range
  tau <- 1 / (sqrt(4 * pi) * kappa * sigma)
  tau^2 * (kappa^4 * mesh$C + 2 * kappa^2 * mesh$G + GCG)
}

#' Geostatistical models with the SPDE approach
#'
#' Fits a Gaussian geostatistical model \eqn{y(s) = x(s)^\top\beta + u(s) +
#' \varepsilon} in which the spatial field \eqn{u} is a Matern field
#' (smoothness 1) represented, through the stochastic partial differential
#' equation (SPDE) approach, as a Gaussian Markov random field on a
#' triangular mesh. The sparse precision matrix makes the model fast for
#' thousands of observations and prediction locations.
#'
#' @param formula Model formula, e.g. \code{log(zinc) ~ 1} or
#'   \code{log(zinc) ~ sqrt(dist)}.
#' @param data An \code{sf} object of points.
#' @param mesh A \code{spat_mesh}; built with defaults when \code{NULL}.
#' @param newdata Optional \code{sf} prediction locations (with covariates).
#' @param engine \code{"native"} (maximum likelihood, always available) or
#'   \code{"inla"} (Bayesian, requires the \pkg{INLA} package).
#' @param prior_range,prior_sigma PC priors for the INLA engine:
#'   \eqn{P(range < r_0) = p} as \code{c(r0, p)} and \eqn{P(\sigma > s_0) =
#'   p} as \code{c(s0, p)}. Defaults are derived from the data.
#' @return An object of class \code{spat_spde} with the estimated
#'   parameters (practical range, marginal standard deviation of the field,
#'   nugget standard deviation), fixed effects with standard errors,
#'   log-likelihood and AIC (native), fitted values, and predictions with
#'   standard errors as an \code{sf} object when \code{newdata} is given.
#' @details The native engine maximises the exact Gaussian likelihood of
#'   the GMRF representation, profiling out the fixed effects by
#'   generalised least squares, with sparse Cholesky factorisation
#'   (\pkg{Matrix}). The precision is \eqn{Q = \tau^2(\kappa^4 C + 2\kappa^2 G
#'   + G C^{-1} G)} with \eqn{\kappa = \sqrt{8}/\rho} for practical range
#'   \eqn{\rho} and \eqn{\tau} set so that the marginal standard deviation is
#'   \eqn{\sigma}. Prediction standard errors refer to the latent surface
#'   \eqn{x^\top\beta + u} and do not include the nugget or the uncertainty of
#'   the estimated parameters.
#' @references Lindgren, F., Rue, H. and Lindstrom, J. (2011). An explicit
#'   link between Gaussian fields and Gaussian Markov random fields: the
#'   stochastic partial differential equation approach. \emph{Journal of the
#'   Royal Statistical Society B}, 73, 423-498. Fuglstad, G.-A., Simpson, D.,
#'   Lindgren, F. and Rue, H. (2019). Constructing priors that penalize the
#'   complexity of Gaussian random fields. \emph{Journal of the American
#'   Statistical Association}, 114, 445-452.
#' @examples
#' mesh <- spat_mesh(meuse_soil, max_edge = 150)
#' fit <- spat_spde(log(zinc) ~ sqrt(dist), meuse_soil, mesh = mesh,
#'                  newdata = meuse_grid)
#' fit
#' plot(fit)
#' @export
spat_spde <- function(formula, data, mesh = NULL, newdata = NULL,
                      engine = c("native", "inla"), prior_range = NULL,
                      prior_sigma = NULL) {
  engine <- match.arg(engine)
  if (!inherits(data, "sf")) stop("'data' must be an sf object of points.", call. = FALSE)
  mesh <- mesh %||% spat_mesh(data)
  d <- sf::st_drop_geometry(data)
  mf <- model.frame(formula, d)
  y <- as.numeric(model.response(mf))
  tt <- stats::delete.response(terms(formula))
  X <- stats::model.matrix(tt, mf)
  cc <- .coords(data)
  Aobs <- .mesh_A(mesh, cc)
  if (engine == "inla") {
    return(.spde_inla(formula, data, y, X, tt, cc, mesh, newdata, prior_range, prior_sigma))
  }
  n <- length(y); p <- ncol(X)
  Cinv <- Matrix::Diagonal(mesh$n, 1 / Matrix::diag(mesh$C))
  GCG <- Matrix::forceSymmetric(mesh$G %*% Cinv %*% mesh$G)
  AtA <- Matrix::crossprod(Aobs)
  AtX <- Matrix::crossprod(Aobs, X); Aty <- Matrix::crossprod(Aobs, y)
  prof <- function(th, full = FALSE) {
    rng <- exp(th[1]); sg <- exp(th[2]); se2 <- exp(2 * th[3])
    Q <- .spde_Q(mesh, rng, sg, GCG)
    Qp <- Matrix::forceSymmetric(Q + AtA / se2)
    ch <- tryCatch(Matrix::Cholesky(Qp, LDL = FALSE, perm = TRUE), error = function(e) NULL)
    if (is.null(ch)) return(1e10)
    sinv <- function(M, AtM) M / se2 - Aobs %*% Matrix::solve(ch, AtM) / se2^2
    SX <- as.matrix(sinv(X, AtX)); Sy <- as.numeric(sinv(y, Aty))
    XtSX <- crossprod(X, SX)
    beta <- solve(XtSX, crossprod(X, Sy))
    r <- y - as.numeric(X %*% beta)
    Sr <- Sy - as.numeric(SX %*% beta)
    ldS <- as.numeric(Matrix::determinant(Qp, logarithm = TRUE)$modulus) -
      as.numeric(Matrix::determinant(Q, logarithm = TRUE)$modulus) + n * log(se2)
    nll <- 0.5 * (ldS + sum(r * Sr) + n * log(2 * pi))
    if (full) return(list(nll = nll, beta = as.numeric(beta), vbeta = solve(XtSX),
                          ch = ch, Q = Q, se2 = se2, r = r))
    nll
  }
  side <- max(diff(range(cc[, 1])), diff(range(cc[, 2])))
  res0 <- stats::residuals(lm(y ~ X - 1))
  th0 <- c(log(side / 4), log(sd(res0) * 0.8), log(sd(res0) * 0.5))
  opt <- stats::optim(th0, prof, method = "Nelder-Mead",
                      control = list(maxit = 2000, reltol = 1e-10))
  opt <- stats::optim(opt$par, prof, method = "BFGS")
  fit <- prof(opt$par, full = TRUE)
  Vth <- tryCatch(solve(stats::optimHess(opt$par, prof)), error = function(e) matrix(NA, 3, 3))
  seth <- sqrt(pmax(diag(Vth), 0))
  q <- stats::qnorm(0.975)
  est <- exp(opt$par)
  params <- data.frame(parameter = c("range (practical, correlation about 0.13)",
                                     "sigma (marginal SD of spatial field)",
                                     "nugget SD"),
                       estimate = est, lower = exp(opt$par - q * seth),
                       upper = exp(opt$par + q * seth))
  sb <- sqrt(diag(fit$vbeta))
  fixed <- data.frame(term = colnames(X), estimate = fit$beta, std_error = sb,
                      z = fit$beta / sb, p_value = 2 * stats::pnorm(-abs(fit$beta / sb)),
                      row.names = NULL)
  uhat <- as.numeric(Matrix::solve(fit$ch, Matrix::crossprod(Aobs, fit$r) / fit$se2))
  fitted <- as.numeric(X %*% fit$beta) + as.numeric(Aobs %*% uhat)
  pred <- NULL
  if (!is.null(newdata)) {
    nd <- sf::st_drop_geometry(newdata)
    Xn <- stats::model.matrix(tt, model.frame(tt, nd))
    An <- .mesh_A(mesh, .coords(newdata))
    mu <- as.numeric(Xn %*% fit$beta) + as.numeric(An %*% uhat)
    vv <- numeric(nrow(Xn))
    for (s0 in split(seq_len(nrow(Xn)), ceiling(seq_len(nrow(Xn)) / 500))) {
      Ai <- An[s0, , drop = FALSE]
      S <- Matrix::solve(fit$ch, Matrix::t(Ai))
      vv[s0] <- Matrix::colSums(Matrix::t(Ai) * S)
    }
    pred <- newdata
    pred$pred <- mu; pred$se <- sqrt(pmax(vv, 0))
  }
  structure(list(formula = formula, engine = "native", params = params, fixed = fixed,
                 logLik = -opt$value, AIC = 2 * opt$value + 2 * (p + 3),
                 fitted = fitted, residuals = y - fitted, field_mesh = uhat,
                 prediction = pred, mesh = mesh, n = n),
            class = "spat_spde")
}

.spde_inla <- function(formula, data, y, X, tt, cc, mesh, newdata, prior_range, prior_sigma) {
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("engine = 'inla' requires the INLA package (https://www.r-inla.org); ",
         "use engine = 'native' otherwise.", call. = FALSE)
  }
  side <- max(diff(range(cc[, 1])), diff(range(cc[, 2])))
  prior_range <- prior_range %||% c(side / 10, 0.5)
  prior_sigma <- prior_sigma %||% c(3 * sd(y), 0.01)
  imesh <- INLA::inla.mesh.create(loc = mesh$loc, tv = mesh$tv)
  spde <- INLA::inla.spde2.pcmatern(imesh, prior.range = prior_range,
                                    prior.sigma = prior_sigma)
  Aobs <- INLA::inla.spde.make.A(imesh, loc = cc)
  Xd <- as.data.frame(X); names(Xd) <- make.names(colnames(X))
  stk <- INLA::inla.stack(data = list(y = y), A = list(Aobs, 1),
                          effects = list(s = seq_len(spde$n.spde), Xd), tag = "est")
  if (!is.null(newdata)) {
    nd <- sf::st_drop_geometry(newdata)
    Xn <- as.data.frame(stats::model.matrix(tt, model.frame(tt, nd)))
    names(Xn) <- names(Xd)
    An <- INLA::inla.spde.make.A(imesh, loc = .coords(newdata))
    stp <- INLA::inla.stack(data = list(y = NA), A = list(An, 1),
                            effects = list(s = seq_len(spde$n.spde), Xn), tag = "pred")
    stk <- INLA::inla.stack(stk, stp)
  }
  env <- new.env(); assign("spde", spde, envir = env)
  fml <- stats::as.formula(paste("y ~ -1 +", paste(names(Xd), collapse = " + "),
                                 "+ f(s, model = spde)"), env = env)
  r <- INLA::inla(fml, data = INLA::inla.stack.data(stk),
                  control.predictor = list(A = INLA::inla.stack.A(stk), compute = TRUE),
                  control.compute = list(dic = TRUE, waic = TRUE))
  hp <- r$summary.hyperpar
  params <- data.frame(parameter = c("range (practical)", "sigma (marginal SD of spatial field)",
                                     "nugget SD"),
                       estimate = c(hp$mean[grep("^Range", rownames(hp))],
                                    hp$mean[grep("^Stdev", rownames(hp))],
                                    1 / sqrt(hp$mean[grep("Gaussian", rownames(hp))])),
                       lower = c(hp[["0.025quant"]][grep("^Range", rownames(hp))],
                                 hp[["0.025quant"]][grep("^Stdev", rownames(hp))],
                                 1 / sqrt(hp[["0.975quant"]][grep("Gaussian", rownames(hp))])),
                       upper = c(hp[["0.975quant"]][grep("^Range", rownames(hp))],
                                 hp[["0.975quant"]][grep("^Stdev", rownames(hp))],
                                 1 / sqrt(hp[["0.025quant"]][grep("Gaussian", rownames(hp))])))
  sf_ <- r$summary.fixed
  fixed <- data.frame(term = colnames(X), estimate = sf_$mean, std_error = sf_$sd,
                      z = sf_$mean / sf_$sd, p_value = 2 * stats::pnorm(-abs(sf_$mean / sf_$sd)),
                      row.names = NULL)
  ie <- INLA::inla.stack.index(stk, "est")$data
  fitted <- r$summary.fitted.values$mean[ie]
  pred <- NULL
  if (!is.null(newdata)) {
    ip <- INLA::inla.stack.index(stk, "pred")$data
    pred <- newdata
    pred$pred <- r$summary.fitted.values$mean[ip]
    pred$se <- r$summary.fitted.values$sd[ip]
  }
  structure(list(formula = formula, engine = "inla", params = params, fixed = fixed,
                 logLik = r$mlik[1, 1], AIC = NA_real_, dic = r$dic$dic, waic = r$waic$waic,
                 fitted = fitted, residuals = y - fitted, prediction = pred, mesh = mesh,
                 n = length(y), inla = r),
            class = "spat_spde")
}

#' @export
print.spat_spde <- function(x, digits = 4, ...) {
  cat(sprintf("<spatML SPDE geostatistical model, engine = %s>\n", x$engine))
  cat(sprintf("  Formula: %s   n = %d, mesh nodes = %d\n",
              paste(deparse(x$formula), collapse = " "), x$n, x$mesh$n))
  cat("  Spatial parameters (estimate and 95% interval):\n")
  pr <- x$params; pr[-1] <- lapply(pr[-1], signif, digits)
  print(pr, row.names = FALSE)
  cat("  Fixed effects:\n")
  fx <- x$fixed; fx[-1] <- lapply(fx[-1], signif, digits)
  print(fx, row.names = FALSE)
  if (x$engine == "native") {
    cat(sprintf("  logLik = %.3f   AIC = %.3f\n", x$logLik, x$AIC))
  } else {
    cat(sprintf("  log marginal likelihood = %.3f   DIC = %.2f   WAIC = %.2f\n",
                x$logLik, x$dic, x$waic))
  }
  if (!is.null(x$prediction)) cat(sprintf("  Predictions at %d locations.\n", nrow(x$prediction)))
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_spde <- function(x, what = c("pred", "se"), ...) {
  what <- match.arg(what)
  if (is.null(x$prediction)) stop("refit with 'newdata' to map predictions.", call. = FALSE)
  cc <- .coords(x$prediction)
  d <- data.frame(x = cc[, 1], y = cc[, 2], value = x$prediction[[what]])
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(name = if (what == "pred") "Prediction" else "Std. error",
                                  option = if (what == "pred") "viridis" else "magma") +
    ggplot2::coord_equal() +
    ggplot2::labs(title = sprintf("SPDE %s", if (what == "pred") "predictions"
                                  else "prediction standard errors"),
                  subtitle = paste(deparse(x$formula), collapse = " "), x = NULL, y = NULL) +
    .theme_spat()
}
