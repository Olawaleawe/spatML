## Graph helpers for areal Bayesian models ---------------------------------------

.adjacency <- function(nb_or_w, n) {
  nbl <- if (inherits(nb_or_w, "spat_weights")) nb_or_w$neighbours else unclass(nb_or_w)
  A <- matrix(0, n, n)
  for (i in seq_len(n)) if (length(nbl[[i]])) A[i, nbl[[i]]] <- 1
  A <- pmax(A, t(A))
  diag(A) <- 0
  A
}

.components <- function(A) {
  n <- nrow(A); comp <- integer(n); k <- 0L
  for (s in seq_len(n)) {
    if (comp[s] > 0) next
    k <- k + 1L; queue <- s; comp[s] <- k
    while (length(queue)) {
      v <- queue[1]; queue <- queue[-1]
      nbr <- which(A[v, ] > 0 & comp == 0)
      comp[nbr] <- k; queue <- c(queue, nbr)
    }
  }
  comp
}

## Scaled ICAR precision (Sorbye and Rue 2014): each connected component is
## scaled so that the geometric mean of its marginal variances is one;
## singletons become independent N(0, 1) effects.
.scaled_icar <- function(A) {
  n <- nrow(A)
  Q <- diag(rowSums(A)) - A
  comp <- .components(A)
  Qs <- matrix(0, n, n)
  scale <- numeric(max(comp))
  for (k in unique(comp)) {
    id <- which(comp == k)
    if (length(id) == 1) {
      Qs[id, id] <- 1; scale[k] <- NA
      next
    }
    e <- eigen(Q[id, id], symmetric = TRUE)
    keep <- e$values > 1e-8 * max(e$values)
    ginv <- e$vectors[, keep, drop = FALSE] %*% (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
    scale[k] <- exp(mean(log(diag(ginv))))
    Qs[id, id] <- Q[id, id] * scale[k]
  }
  list(Q = Qs, components = comp, scale = scale)
}

.loglik_family <- function(family, y, eta, N) {
  if (family == "poisson") {
    mu <- exp(eta)
    list(ll = sum(stats::dpois(y, mu, log = TRUE)), g = y - mu, W = mu)
  } else {
    p <- stats::plogis(eta)
    list(ll = sum(stats::dbinom(y, N, p, log = TRUE)), g = y - N * p, W = N * p * (1 - p))
  }
}

#' Bayesian disease mapping with BYM2, Besag (ICAR) or iid random effects
#'
#' Fits the hierarchical models used for small-area disease mapping:
#' counts \eqn{y_i \sim \mathrm{Poisson}(E_i \theta_i)} (or binomial) with
#' \eqn{\log \theta_i = x_i^\top\beta + b_i}. In the BYM2 model (Riebler et
#' al. 2016) the area effect is \eqn{b_i = \sigma(\sqrt{1-\phi}\,v_i +
#' \sqrt{\phi}\,u_i)}, where \eqn{v} is unstructured noise, \eqn{u} a scaled
#' intrinsic conditional autoregressive (ICAR) field, \eqn{\sigma} the total
#' standard deviation and \eqn{\phi} the proportion of variance that is
#' spatially structured.
#'
#' @param formula Formula with the observed counts on the left and area-level
#'   covariates on the right, e.g. \code{SID74 ~ nwprop74} or \code{SID74 ~ 1}.
#' @param data An \code{sf} object of areas.
#' @param expected Name of a column with expected counts (Poisson). If
#'   \code{NULL}, expected counts are computed from \code{population} by
#'   indirect standardisation.
#' @param population Name of the column with the population at risk (used
#'   when \code{expected} is \code{NULL}).
#' @param trials Name of the column of binomial trials (binomial family).
#' @param model \code{"bym2"}, \code{"besag"} (ICAR only) or \code{"iid"}.
#' @param family \code{"poisson"} or \code{"binomial"}.
#' @param w A \code{spat_nb} or \code{spat_weights} object defining the
#'   neighbourhood graph; queen contiguity by default.
#' @param engine \code{"native"} (Laplace approximation, always available)
#'   or \code{"inla"} (full INLA, requires the \pkg{INLA} package).
#' @param pc_sigma PC prior on the total standard deviation: \eqn{P(\sigma >
#'   U) = \alpha} with \code{c(U, alpha)}.
#' @param pc_phi PC prior on \eqn{\phi} for the INLA engine:
#'   \eqn{P(\phi < u) = \alpha} with \code{c(u, alpha)}.
#' @param threshold Relative risk threshold for exceedance probabilities.
#' @param nsamp Posterior draws used for WAIC and DIC (native engine).
#' @param seed Optional random seed.
#' @return An object of class \code{spat_bym2} with \code{fixed} (posterior
#'   summaries of the regression coefficients), \code{hyper} (standard
#'   deviation, precision and, for BYM2, the mixing parameter \eqn{\phi}),
#'   \code{areas} (the input \code{sf} with posterior mean, median and 95\%
#'   interval of each area's relative risk, the exceedance probability
#'   \eqn{P(\theta_i > threshold)} and the area random effect), the
#'   log marginal likelihood, DIC and WAIC.
#' @details The native engine maximises the Laplace approximation of the
#'   marginal posterior of the hyperparameters (log standard deviation and
#'   logit mixing parameter) and reports the Gaussian approximation of the
#'   latent field at that mode. This is the empirical Bayes integration
#'   strategy of INLA (\code{int.strategy = "eb"}); it ignores hyperparameter
#'   uncertainty in the latent summaries, which is small when the number of
#'   areas is moderate or large. The native engine uses a PC prior on
#'   \eqn{\sigma} and a uniform prior on \eqn{\phi}; the INLA engine uses PC
#'   priors on both. The ICAR component is scaled (Sorbye and Rue 2014) and
#'   constrained to sum to zero in every connected component; islands receive
#'   independent effects. The fixed effects have N(0, 1000) priors.
#' @references Besag, J., York, J. and Mollie, A. (1991). Bayesian image
#'   restoration, with two applications in spatial statistics. \emph{Annals
#'   of the Institute of Statistical Mathematics}, 43, 1-20. Riebler, A.,
#'   Sorbye, S. H., Simpson, D. and Rue, H. (2016). An intuitive Bayesian
#'   spatial model for disease mapping that accounts for scaling.
#'   \emph{Statistical Methods in Medical Research}, 25, 1145-1165. Sorbye, S.
#'   H. and Rue, H. (2014). Scaling intrinsic Gaussian Markov random field
#'   priors in spatial modelling. \emph{Spatial Statistics}, 8, 39-51. Rue, H.,
#'   Martino, S. and Chopin, N. (2009). Approximate Bayesian inference for
#'   latent Gaussian models by using integrated nested Laplace
#'   approximations. \emph{Journal of the Royal Statistical Society B}, 71,
#'   319-392.
#' @examples
#' fit <- spat_bym2(SID74 ~ nwprop74, nc_sids, population = "BIR74", seed = 1)
#' fit
#' plot(fit)
#' plot(fit, type = "exceedance")
#' @export
spat_bym2 <- function(formula, data, expected = NULL, population = NULL, trials = NULL,
                      model = c("bym2", "besag", "iid"), family = c("poisson", "binomial"),
                      w = NULL, engine = c("native", "inla"), pc_sigma = c(1, 0.01),
                      pc_phi = c(0.5, 2 / 3), threshold = 1, nsamp = 1000, seed = NULL) {
  model <- match.arg(model); family <- match.arg(family); engine <- match.arg(engine)
  if (!inherits(data, "sf")) stop("'data' must be an sf object of areas.", call. = FALSE)
  d <- sf::st_drop_geometry(data)
  mf <- model.frame(formula, d)
  y <- as.numeric(model.response(mf))
  X <- stats::model.matrix(terms(formula), mf)
  n <- length(y); p <- ncol(X)
  if (nrow(mf) != nrow(d)) stop("missing values are not allowed.", call. = FALSE)
  if (family == "poisson") {
    if (!is.null(expected)) {
      E <- d[[expected]]
    } else if (!is.null(population)) {
      E <- d[[population]] * sum(y) / sum(d[[population]])
    } else stop("supply 'expected' or 'population' for the Poisson family.", call. = FALSE)
    if (any(E <= 0)) stop("expected counts must be positive.", call. = FALSE)
    off <- log(E); N <- NULL
  } else {
    if (is.null(trials)) stop("supply 'trials' for the binomial family.", call. = FALSE)
    N <- d[[trials]]; off <- rep(0, n); E <- NULL
  }
  if (model != "iid") {
    w <- w %||% spat_neighbors(data, type = "queen")
    A <- .adjacency(w, n)
  } else A <- NULL
  .set_seed(seed)
  res <- if (engine == "native") {
    .bym2_native(y, X, off, N, A, model, family, pc_sigma, threshold, nsamp)
  } else {
    .bym2_inla(y, X, off, E, N, A, model, family, pc_sigma, pc_phi, threshold, d, formula)
  }
  rr_name <- if (family == "poisson") "rr" else "prob"
  ar <- res$areas
  names(ar) <- sub("^rr", rr_name, names(ar))
  areas <- cbind(data, observed = y, expected = if (is.null(E)) NA_real_ else E, ar)
  areas <- sf::st_as_sf(areas)
  structure(c(res[setdiff(names(res), "areas")],
              list(areas = areas, model = model, family = family, engine = engine,
                   formula = formula, threshold = threshold, n = n,
                   n_components = if (is.null(A)) n else max(.components(A)))),
            class = "spat_bym2")
}

.bym2_native <- function(y, X, off, N, A, model, family, pc_sigma, threshold, nsamp) {
  n <- length(y); p <- ncol(X)
  has_v <- model %in% c("bym2", "iid"); has_u <- model %in% c("bym2", "besag")
  blocks <- list(diag(1e-3, p))
  if (has_v) blocks <- c(blocks, list(diag(n)))
  if (has_u) {
    sc <- .scaled_icar(A)
    Qu <- sc$Q
    for (k in unique(sc$components)) {
      id <- which(sc$components == k)
      if (length(id) > 1) Qu[id, id] <- Qu[id, id] + 1e4 / length(id)
    }
    blocks <- c(blocks, list(Qu))
  }
  dims <- vapply(blocks, nrow, numeric(1))
  P <- matrix(0, sum(dims), sum(dims))
  st <- cumsum(c(0, dims))
  for (b in seq_along(blocks)) P[st[b] + seq_len(dims[b]), st[b] + seq_len(dims[b])] <- blocks[[b]]
  logdetP <- as.numeric(determinant(P, logarithm = TRUE)$modulus)
  Mfun <- function(sigma, phi) {
    parts <- list(X)
    if (model == "bym2") parts <- c(parts, list(diag(sigma * sqrt(1 - phi), n), diag(sigma * sqrt(phi), n)))
    if (model == "iid") parts <- c(parts, list(diag(sigma, n)))
    if (model == "besag") parts <- c(parts, list(diag(sigma, n)))
    do.call(cbind, parts)
  }
  z_start <- rep(0, sum(dims))
  init <- if (family == "poisson") log(sum(y) / sum(exp(off))) else stats::qlogis(sum(y) / sum(N))
  z_start[1] <- if (colnames(X)[1] == "(Intercept)") init else 0
  mode_fit <- function(M, z) {
    obj_old <- -Inf
    for (it in seq_len(100)) {
      eta <- off + as.numeric(M %*% z)
      lf <- .loglik_family(family, y, eta, N)
      H <- crossprod(M * sqrt(lf$W)) + P
      grad <- crossprod(M, lf$g) - P %*% z
      step <- as.numeric(solve(H, grad))
      obj <- lf$ll - 0.5 * sum(z * (P %*% z))
      t <- 1
      repeat {
        zn <- z + t * step
        en <- off + as.numeric(M %*% zn)
        on <- .loglik_family(family, y, en, N)$ll - 0.5 * sum(zn * (P %*% zn))
        if (is.finite(on) && on >= obj - 1e-10) break
        t <- t / 2
        if (t < 1e-8) { zn <- z; on <- obj; break }
      }
      z <- zn
      if (abs(on - obj_old) < 1e-9) break
      obj_old <- on
    }
    eta <- off + as.numeric(M %*% z)
    lf <- .loglik_family(family, y, eta, N)
    H <- crossprod(M * sqrt(lf$W)) + P
    list(z = z, H = H, ll = lf$ll, obj = lf$ll - 0.5 * sum(z * (P %*% z)))
  }
  lam <- -log(pc_sigma[2]) / pc_sigma[1]
  zcur <- z_start
  lmarg <- function(th) {
    sigma <- exp(th[1]); phi <- if (model == "bym2") stats::plogis(th[2]) else 1
    M <- Mfun(sigma, phi)
    f <- mode_fit(M, zcur)
    zcur <<- f$z
    ldH <- as.numeric(determinant(f$H, logarithm = TRUE)$modulus)
    lp <- log(lam) - lam * sigma + th[1]
    if (model == "bym2") lp <- lp + log(phi) + log(1 - phi)
    f$obj - 0.5 * ldH + 0.5 * logdetP + lp
  }
  th0 <- if (model == "bym2") c(log(0.5), 0) else log(0.5)
  if (model == "bym2") {
    opt <- stats::optim(th0, function(t) -lmarg(t), method = "Nelder-Mead",
                        control = list(reltol = 1e-10, maxit = 500))
  } else {
    o1 <- stats::optimize(function(t) -lmarg(t), c(-8, 3))
    opt <- list(par = o1$minimum, value = o1$objective)
  }
  th <- opt$par
  Hth <- tryCatch(stats::optimHess(th, function(t) -lmarg(t)), error = function(e) NULL)
  Vth <- tryCatch(solve(Hth), error = function(e) matrix(NA_real_, length(th), length(th)))
  sigma <- exp(th[1]); phi <- if (model == "bym2") stats::plogis(th[2]) else NA_real_
  M <- Mfun(sigma, if (model == "bym2") phi else 1)
  f <- mode_fit(M, zcur)
  V <- solve(f$H)
  z <- f$z
  beta <- z[seq_len(p)]; sdb <- sqrt(diag(V)[seq_len(p)])
  q <- stats::qnorm(0.975)
  fixed <- data.frame(term = colnames(X), mean = beta, sd = sdb, lower = beta - q * sdb,
                      upper = beta + q * sdb, row.names = NULL)
  fixed$exp_mean <- exp(beta)
  se_th <- sqrt(pmax(diag(Vth), 0))
  hyper <- data.frame(parameter = "sigma (total SD of area effects)", mode = sigma,
                      lower = exp(th[1] - q * se_th[1]), upper = exp(th[1] + q * se_th[1]))
  hyper <- rbind(hyper, data.frame(parameter = "precision (1/sigma^2)", mode = 1 / sigma^2,
                                   lower = 1 / hyper$upper[1]^2, upper = 1 / hyper$lower[1]^2))
  if (model == "bym2") {
    hyper <- rbind(hyper, data.frame(parameter = "phi (spatial share of variance)", mode = phi,
                                     lower = stats::plogis(th[2] - q * se_th[2]),
                                     upper = stats::plogis(th[2] + q * se_th[2])))
  }
  lp_mean <- as.numeric(M %*% z)
  lp_sd <- sqrt(pmax(rowSums((M %*% V) * M), 0))
  B <- M[, -seq_len(p), drop = FALSE]
  zr <- z[-seq_len(p)]
  re_mean <- as.numeric(B %*% zr)
  re_sd <- sqrt(pmax(rowSums((B %*% V[-seq_len(p), -seq_len(p)]) * B), 0))
  if (family == "poisson") {
    trans <- exp; lthr <- log(threshold)
  } else {
    trans <- stats::plogis; lthr <- stats::qlogis(min(max(threshold, 1e-9), 1 - 1e-9))
  }
  areas <- data.frame(
    rr_mean = if (family == "poisson") exp(lp_mean + lp_sd^2 / 2) else trans(lp_mean),
    rr_median = trans(lp_mean), rr_lower = trans(lp_mean - q * lp_sd),
    rr_upper = trans(lp_mean + q * lp_sd),
    prob_exceed = stats::pnorm((lp_mean - lthr) / lp_sd), re_mean = re_mean, re_sd = re_sd)
  L <- t(chol(V))
  draws <- matrix(rnorm(length(z) * nsamp), length(z))
  Z <- z + L %*% draws
  Eta <- off + M %*% Z
  pll <- if (family == "poisson") stats::dpois(y, exp(Eta), log = TRUE)
         else stats::dbinom(y, N, stats::plogis(Eta), log = TRUE)
  pll <- matrix(pll, n)
  lppd <- sum(log(rowMeans(exp(pll))))
  pwaic <- sum(apply(pll, 1, stats::var))
  dev <- -2 * colSums(pll)
  dmean <- -2 * .loglik_family(family, y, off + lp_mean, N)$ll
  list(fixed = fixed, hyper = hyper, areas = areas,
       mlik = -opt$value, waic = -2 * (lppd - pwaic), p_waic = pwaic,
       dic = 2 * mean(dev) - dmean, p_dic = mean(dev) - dmean,
       linear_predictor = data.frame(mean = lp_mean, sd = lp_sd))
}

.bym2_inla <- function(y, X, off, E, N, A, model, family, pc_sigma, pc_phi, threshold, d, formula) {
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("engine = 'inla' requires the INLA package (https://www.r-inla.org); ",
         "use engine = 'native' otherwise.", call. = FALSE)
  }
  n <- length(y)
  dd <- d
  dd$.area <- seq_len(n)
  G <- if (!is.null(A)) Matrix::Matrix(A, sparse = TRUE) else NULL
  hyper <- list(prec = list(prior = "pc.prec", param = pc_sigma))
  if (model == "bym2") hyper$phi <- list(prior = "pc", param = pc_phi)
  env <- new.env(parent = environment(formula))
  assign("G", G, envir = env); assign("hyp", hyper, envir = env)
  fterm <- switch(model,
    bym2 = "f(.area, model = 'bym2', graph = G, scale.model = TRUE, constr = TRUE, hyper = hyp)",
    besag = "f(.area, model = 'besag', graph = G, scale.model = TRUE, constr = TRUE, hyper = hyp)",
    iid = "f(.area, model = 'iid', hyper = hyp)")
  fml <- stats::as.formula(paste(paste(deparse(formula), collapse = " "), "+", fterm), env = env)
  args <- list(formula = fml, family = family, data = dd,
               control.predictor = list(compute = TRUE),
               control.compute = list(dic = TRUE, waic = TRUE, mlik = TRUE,
                                      return.marginals.predictor = TRUE),
               control.fixed = list(prec = 1e-3))
  if (family == "poisson") args$E <- E else args$Ntrials <- N
  r <- do.call(INLA::inla, args)
  sf_ <- r$summary.fixed
  fixed <- data.frame(term = rownames(sf_), mean = sf_$mean, sd = sf_$sd,
                      lower = sf_[["0.025quant"]], upper = sf_[["0.975quant"]], row.names = NULL)
  fixed$exp_mean <- exp(fixed$mean)
  hp <- r$summary.hyperpar
  prec_row <- grep("^Precision", rownames(hp))[1]
  sig <- INLA::inla.zmarginal(INLA::inla.tmarginal(function(x) 1 / sqrt(x),
                                                    r$marginals.hyperpar[[prec_row]]),
                              silent = TRUE)
  hyper_out <- data.frame(parameter = c("sigma (total SD of area effects)", "precision (1/sigma^2)"),
                          mode = c(sig$mean, hp$mean[prec_row]),
                          lower = c(sig$quant0.025, hp[["0.025quant"]][prec_row]),
                          upper = c(sig$quant0.975, hp[["0.975quant"]][prec_row]))
  phi_row <- grep("^Phi", rownames(hp))
  if (length(phi_row)) {
    hyper_out <- rbind(hyper_out, data.frame(parameter = "phi (spatial share of variance)",
                                             mode = hp$mean[phi_row],
                                             lower = hp[["0.025quant"]][phi_row],
                                             upper = hp[["0.975quant"]][phi_row]))
  }
  names(hyper_out)[2] <- "mode"
  fv <- r$summary.fitted.values[seq_len(n), ]
  lthr <- if (family == "poisson") log(threshold) else stats::qlogis(threshold)
  pex <- vapply(seq_len(n), function(i)
    1 - INLA::inla.pmarginal(lthr, r$marginals.linear.predictor[[i]]), numeric(1))
  re <- r$summary.random$.area[seq_len(n), ]
  areas <- data.frame(rr_mean = fv$mean, rr_median = fv[["0.5quant"]],
                      rr_lower = fv[["0.025quant"]], rr_upper = fv[["0.975quant"]],
                      prob_exceed = pex, re_mean = re$mean, re_sd = re$sd)
  list(fixed = fixed, hyper = hyper_out, areas = areas, mlik = r$mlik[1, 1],
       waic = r$waic$waic, p_waic = r$waic$p.eff, dic = r$dic$dic, p_dic = r$dic$p.eff,
       inla = r)
}

#' @export
print.spat_bym2 <- function(x, digits = 4, ...) {
  lab <- c(bym2 = "BYM2", besag = "Besag (ICAR)", iid = "iid")[[x$model]]
  cat(sprintf("<spatML Bayesian disease mapping: %s, %s, engine = %s>\n", lab, x$family, x$engine))
  cat(sprintf("  Formula: %s   areas = %d, connected components = %d\n",
              paste(deparse(x$formula), collapse = " "), x$n, x$n_components))
  cat("  Fixed effects (posterior mean, sd, 95% interval; exp_mean = relative risk):\n")
  fx <- x$fixed; fx[-1] <- lapply(fx[-1], signif, digits)
  print(fx, row.names = FALSE)
  cat(sprintf("  Hyperparameters (%s):\n", if (x$engine == "native")
    "posterior mode and approximate 95% interval" else "posterior mean and 95% interval"))
  hy <- x$hyper; hy[-1] <- lapply(hy[-1], signif, digits)
  print(hy, row.names = FALSE)
  cat(sprintf("  log marginal likelihood = %.3f   DIC = %.2f (pD %.1f)   WAIC = %.2f (pW %.1f)\n",
              x$mlik, x$dic, x$p_dic, x$waic, x$p_waic))
  cat(sprintf("  Areas with P(%s > %s) > 0.8: %d\n",
              if (x$family == "poisson") "RR" else "p", x$threshold,
              sum(x$areas$prob_exceed > 0.8)))
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_bym2 <- function(x, type = c("rr", "exceedance", "effect", "uncertainty"), ...) {
  type <- match.arg(type)
  a <- x$areas
  pre <- if (x$family == "poisson") "rr" else "prob"
  col <- switch(type, rr = paste0(pre, "_mean"), exceedance = "prob_exceed",
                effect = "re_mean", uncertainty = "width")
  if (type == "uncertainty") a$width <- a[[paste0(pre, "_upper")]] - a[[paste0(pre, "_lower")]]
  p <- ggplot2::ggplot(a) +
    ggplot2::geom_sf(ggplot2::aes(fill = .data[[col]]), colour = "grey40", linewidth = 0.1)
  p <- p + switch(type,
    rr = if (x$family == "poisson")
      ggplot2::scale_fill_gradient2(name = "Posterior\nmean RR", low = "#2166AC", mid = "white",
                                    high = "#B2182B", midpoint = 1)
      else ggplot2::scale_fill_viridis_c(name = "Posterior\nmean p"),
    exceedance = ggplot2::scale_fill_gradient2(name = sprintf("P(%s > %s)",
                                                              if (x$family == "poisson") "RR" else "p",
                                                              x$threshold),
                                               low = "#2166AC", mid = "white", high = "#B2182B",
                                               midpoint = 0.5, limits = c(0, 1)),
    effect = ggplot2::scale_fill_gradient2(name = "Area\neffect", low = "#2166AC", mid = "white",
                                           high = "#B2182B", midpoint = 0),
    uncertainty = ggplot2::scale_fill_viridis_c(name = "95% interval\nwidth", option = "magma"))
  ttl <- switch(type, rr = "Smoothed relative risk", exceedance = "Exceedance probability",
                effect = "Area random effect (log scale)", uncertainty = "Posterior uncertainty")
  p + ggplot2::labs(title = ttl, subtitle = sprintf("%s model, %s engine",
                                                    toupper(x$model), x$engine)) +
    .theme_spat()
}
