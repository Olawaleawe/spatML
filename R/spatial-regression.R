#' Spatial lag and spatial error regression models
#'
#' Fits simultaneous autoregressive (SAR) regression models by maximum
#' likelihood. The spatial lag model \eqn{y = \rho W y + X\beta +
#' \varepsilon} captures spillovers of the outcome between neighbours; the
#' spatial error model \eqn{y = X\beta + u,\; u = \lambda W u + \varepsilon}
#' captures spatially autocorrelated omitted factors.
#'
#' @param formula Model formula.
#' @param data An \code{sf} object (or data frame with \code{w}).
#' @param w A \code{spat_weights} object; built automatically for \code{sf}
#'   input when \code{NULL}.
#' @param model \code{"lag"} or \code{"error"}.
#' @return An object of class \code{spat_sar} with the coefficient table,
#'   the spatial parameter with its standard error, log-likelihood, AIC,
#'   a likelihood ratio test against ordinary least squares, residuals,
#'   fitted values and, for the lag model, direct, indirect and total
#'   impacts (LeSage and Pace 2009).
#' @details The log-determinant \eqn{\log|I - \rho W|} is computed from the
#'   eigenvalues of \eqn{W}, so the method suits up to a few thousand areas.
#'   Standard errors are asymptotic, from the analytical information matrix
#'   (Anselin 1988), as in \pkg{spatialreg}.
#' @references Anselin, L. (1988). \emph{Spatial Econometrics: Methods and
#'   Models}. Kluwer. LeSage, J. and Pace, R. K. (2009). \emph{Introduction
#'   to Spatial Econometrics}. CRC Press.
#' @examples
#' nc_sids$rate74 <- 1000 * nc_sids$SID74 / nc_sids$BIR74
#' lag <- spat_sar(rate74 ~ nwprop74, nc_sids, model = "lag")
#' lag
#' err <- spat_sar(rate74 ~ nwprop74, nc_sids, model = "error")
#' err$impacts
#' @export
spat_sar <- function(formula, data, w = NULL, model = c("lag", "error")) {
  model <- match.arg(model)
  w <- .as_weights(w, data)
  d <- .drop_geom(data)
  mf <- model.frame(formula, d)
  y <- as.numeric(model.response(mf))
  X <- stats::model.matrix(terms(formula), mf)
  n <- length(y); p <- ncol(X)
  if (n != w$n) stop("data and weights differ in size.", call. = FALSE)
  W <- as.matrix(w)
  eig <- Re(eigen(W, only.values = TRUE)$values)
  lo <- 1 / min(eig) + 1e-6; hi <- 1 / max(eig) - 1e-6
  ldet <- function(r) sum(log(1 - r * eig))
  Wy <- as.numeric(W %*% y)
  QR <- qr(X)
  if (model == "lag") {
    e0 <- qr.resid(QR, y); eL <- qr.resid(QR, Wy)
    conc <- function(r) n / 2 * log(sum((e0 - r * eL)^2) / n) - ldet(r)
    r <- stats::optimize(conc, c(lo, hi))$minimum
    beta <- qr.coef(QR, y) - r * qr.coef(QR, Wy)
    res <- as.numeric(y - r * Wy - X %*% beta)
  } else {
    WX <- W %*% X
    conc <- function(r) {
      ys <- y - r * Wy; Xs <- X - r * WX
      n / 2 * log(sum(qr.resid(qr(Xs), ys)^2) / n) - ldet(r)
    }
    r <- stats::optimize(conc, c(lo, hi))$minimum
    ys <- y - r * Wy; Xs <- X - r * WX
    beta <- qr.coef(qr(Xs), ys)
    res <- as.numeric(ys - Xs %*% beta)
  }
  s2 <- sum(res^2) / n
  ll <- ldet(r) - n / 2 * log(2 * pi * s2) - n / 2
  A <- diag(n) - r * W
  if (model == "lag") {
    WA <- W %*% solve(A)
    WAXb <- as.numeric(WA %*% (X %*% beta))
    info <- matrix(0, p + 2, p + 2)
    info[1:p, 1:p] <- crossprod(X) / s2
    info[1:p, p + 1] <- info[p + 1, 1:p] <- crossprod(X, WAXb) / s2
    info[p + 1, p + 1] <- sum(diag(WA %*% WA)) + sum(WA * WA) + sum(WAXb^2) / s2
    info[p + 1, p + 2] <- info[p + 2, p + 1] <- sum(diag(WA)) / s2
    info[p + 2, p + 2] <- n / (2 * s2^2)
    V <- tryCatch(solve(info), error = function(e) matrix(NA_real_, p + 2, p + 2))
    se <- sqrt(pmax(diag(V), 0))
  } else {
    B <- W %*% solve(A)
    AX <- A %*% X
    Vb <- tryCatch(s2 * solve(crossprod(AX)), error = function(e) matrix(NA_real_, p, p))
    il <- matrix(c(sum(diag(B %*% B)) + sum(B * B), sum(diag(B)) / s2,
                   sum(diag(B)) / s2, n / (2 * s2^2)), 2, 2)
    Vl <- tryCatch(solve(il), error = function(e) matrix(NA_real_, 2, 2))
    V <- matrix(0, p + 2, p + 2)
    V[1:p, 1:p] <- Vb; V[p + 1:2, p + 1:2] <- Vl
    se <- sqrt(pmax(diag(V), 0))
  }
  ols <- lm.fit(X, y)
  s2o <- sum(ols$residuals^2) / n
  ll0 <- -n / 2 * log(2 * pi * s2o) - n / 2
  coefs <- data.frame(term = colnames(X), estimate = as.numeric(beta),
                      std_error = se[seq_len(p)])
  coefs$z <- coefs$estimate / coefs$std_error
  coefs$p_value <- 2 * pnorm(-abs(coefs$z))
  impacts <- NULL
  if (model == "lag") {
    keep <- colnames(X) != "(Intercept)"
    direct_mult <- mean(1 / (1 - r * eig))
    total_mult <- mean(solve(diag(n) - r * W, rep(1, n)))
    impacts <- data.frame(term = colnames(X)[keep],
                          direct = beta[keep] * direct_mult,
                          indirect = beta[keep] * (total_mult - direct_mult),
                          total = beta[keep] * total_mult, row.names = NULL)
  }
  fitted <- y - res
  structure(list(model = model, formula = formula, coefficients = coefs,
                 spatial = c(estimate = r, std_error = se[p + 1],
                             z = r / se[p + 1], p_value = 2 * pnorm(-abs(r / se[p + 1]))),
                 sigma2 = s2, logLik = ll, AIC = -2 * ll + 2 * (p + 2),
                 AIC_ols = -2 * ll0 + 2 * (p + 1),
                 LR = c(statistic = 2 * (ll - ll0),
                        p_value = stats::pchisq(2 * (ll - ll0), 1, lower.tail = FALSE)),
                 residuals = res, fitted = fitted, impacts = impacts, n = n, vcov = V,
                 residual_moran = spat_moran(res, w, nsim = 0)),
            class = "spat_sar")
}

#' @export
print.spat_sar <- function(x, digits = 4, ...) {
  cat(sprintf("<Spatial %s model (maximum likelihood)>\n",
              if (x$model == "lag") "lag" else "error"))
  cat(sprintf("  Formula: %s   n = %d\n", paste(deparse(x$formula), collapse = " "), x$n))
  cf <- x$coefficients
  cf[-1] <- lapply(cf[-1], signif, digits)
  cf$sig <- .pstars(x$coefficients$p_value)
  print(cf, row.names = FALSE)
  nm <- if (x$model == "lag") "rho" else "lambda"
  cat(sprintf("  %s = %.4f (SE %.4f, z = %.2f, p = %s)\n", nm, x$spatial[["estimate"]],
              x$spatial[["std_error"]], x$spatial[["z"]],
              format.pval(x$spatial[["p_value"]], digits = 3)))
  cat(sprintf("  LR test vs OLS: %.3f, p = %s\n", x$LR[["statistic"]],
              format.pval(x$LR[["p_value"]], digits = 3)))
  cat(sprintf("  logLik = %.3f, AIC = %.3f (OLS AIC = %.3f)\n", x$logLik, x$AIC, x$AIC_ols))
  cat(sprintf("  Residual Moran's I = %.4f (p = %s)\n", x$residual_moran$I,
              format.pval(x$residual_moran$p_value, digits = 3)))
  if (!is.null(x$impacts)) {
    cat("  Impacts (average effects):\n")
    im <- x$impacts; im[-1] <- lapply(im[-1], signif, digits)
    print(im, row.names = FALSE)
  }
  invisible(x)
}

.gwr_weights <- function(d, h, kernel) {
  switch(kernel,
         bisquare = ifelse(d < h, (1 - (d / h)^2)^2, 0),
         gaussian = exp(-0.5 * (d / h)^2),
         exponential = exp(-d / h),
         tricube = ifelse(d < h, (1 - (d / h)^3)^3, 0))
}

.gwr_bw <- function(D, bw, adaptive, kernel) {
  if (adaptive) {
    k <- min(max(round(bw), 2), ncol(D))
    h <- apply(D, 1, function(r) sort(r)[k])
    h <- h * (1 + 1e-10) + 1e-12
  } else h <- rep(bw, nrow(D))
  .gwr_weights(D, h, kernel)
}

.gwr_core <- function(X, y, Wm, loo = FALSE) {
  n <- nrow(X); p <- ncol(X)
  B <- matrix(NA_real_, n, p); S <- matrix(0, n, n)
  for (i in seq_len(n)) {
    wi <- Wm[i, ]
    if (loo) wi[i] <- 0
    XtW <- t(X * wi)
    A <- tryCatch(solve(XtW %*% X, XtW), error = function(e) NULL)
    if (is.null(A)) return(NULL)
    B[i, ] <- A %*% y
    S[i, ] <- X[i, ] %*% A
  }
  list(B = B, S = S)
}

#' Geographically weighted regression
#'
#' Fits a geographically weighted regression (GWR) in which regression
#' coefficients vary smoothly over space, estimated by kernel-weighted
#' least squares at every location. The bandwidth is chosen by
#' leave-one-out cross-validation or corrected AIC when not supplied.
#'
#' @param formula Model formula.
#' @param data An \code{sf} object.
#' @param bandwidth Bandwidth: number of nearest neighbours if
#'   \code{adaptive = TRUE}, otherwise a distance. Selected automatically
#'   when \code{NULL}.
#' @param kernel \code{"bisquare"}, \code{"gaussian"}, \code{"exponential"}
#'   or \code{"tricube"}.
#' @param adaptive Logical; adaptive (nearest neighbour) or fixed
#'   bandwidth.
#' @param criterion Bandwidth selection criterion: \code{"CV"} or
#'   \code{"AICc"}.
#' @return An object of class \code{spat_gwr} with local coefficients,
#'   standard errors and t-values (as an \code{sf} object), local
#'   R-squared, the bandwidth, effective number of parameters, AICc and the
#'   AICc of the global OLS model.
#' @references Fotheringham, A. S., Brunsdon, C. and Charlton, M. (2002).
#'   \emph{Geographically Weighted Regression}. Wiley.
#' @examples
#' g <- spat_gwr(log(zinc) ~ sqrt(dist) + elev, meuse_soil)
#' g
#' plot(g)
#' @export
spat_gwr <- function(formula, data, bandwidth = NULL,
                     kernel = c("bisquare", "gaussian", "exponential", "tricube"),
                     adaptive = TRUE, criterion = c("CV", "AICc")) {
  kernel <- match.arg(kernel); criterion <- match.arg(criterion)
  if (!inherits(data, "sf")) stop("'data' must be an sf object.", call. = FALSE)
  d <- sf::st_drop_geometry(data)
  mf <- model.frame(formula, d)
  y <- as.numeric(model.response(mf))
  X <- stats::model.matrix(terms(formula), mf)
  n <- length(y); p <- ncol(X)
  D <- .dist_matrix(.coords(data), .coords(data), .is_longlat(data))
  aicc <- function(rss, trS) {
    n * log(rss / n) + n * log(2 * pi) + n * (n + trS) / (n - 2 - trS)
  }
  score <- function(bw) {
    Wm <- .gwr_bw(D, bw, adaptive, kernel)
    if (criterion == "CV") {
      r <- .gwr_core(X, y, Wm, loo = TRUE)
      if (is.null(r)) return(Inf)
      sum((y - rowSums(X * r$B))^2)
    } else {
      r <- .gwr_core(X, y, Wm)
      if (is.null(r)) return(Inf)
      aicc(sum((y - rowSums(X * r$B))^2), sum(diag(r$S)))
    }
  }
  if (is.null(bandwidth)) {
    if (adaptive) {
      lo <- p + 2; hi <- n
    } else {
      dd <- D[upper.tri(D)]
      lo <- stats::quantile(dd, 0.02); hi <- max(dd)
    }
    gr <- (sqrt(5) - 1) / 2
    a <- lo; b <- hi
    c1 <- b - gr * (b - a); c2 <- a + gr * (b - a)
    f1 <- score(c1); f2 <- score(c2)
    tol <- if (adaptive) 1 else (hi - lo) * 1e-4
    while (abs(b - a) > tol) {
      if (f1 < f2) { b <- c2; c2 <- c1; f2 <- f1; c1 <- b - gr * (b - a); f1 <- score(c1) }
      else { a <- c1; c1 <- c2; f1 <- f2; c2 <- a + gr * (b - a); f2 <- score(c2) }
    }
    bandwidth <- (a + b) / 2
    if (adaptive) {
      cand <- unique(pmin(pmax(round(bandwidth) + (-2:2), lo), hi))
      bandwidth <- cand[which.min(vapply(cand, score, numeric(1)))]
    }
  }
  Wm <- .gwr_bw(D, bandwidth, adaptive, kernel)
  r <- .gwr_core(X, y, Wm)
  if (is.null(r)) stop("singular local regressions: increase the bandwidth.", call. = FALSE)
  yhat <- rowSums(X * r$B)
  res <- y - yhat
  rss <- sum(res^2)
  trS <- sum(diag(r$S)); trStS <- sum(r$S^2)
  sigma2 <- rss / (n - 2 * trS + trStS)
  se <- matrix(NA_real_, n, p)
  for (i in seq_len(n)) {
    XtW <- t(X * Wm[i, ])
    Ci <- solve(XtW %*% X, XtW)
    se[i, ] <- sqrt(rowSums(Ci^2) * sigma2)
  }
  local_r2 <- vapply(seq_len(n), function(i) {
    wi <- Wm[i, ]; ybar <- sum(wi * y) / sum(wi)
    1 - sum(wi * res^2) / sum(wi * (y - ybar)^2)
  }, numeric(1))
  nm <- make.names(colnames(X))
  nm[colnames(X) == "(Intercept)"] <- "Intercept"
  coefs <- as.data.frame(r$B); names(coefs) <- nm
  ses <- as.data.frame(se); names(ses) <- paste0(nm, "_se")
  tv <- as.data.frame(r$B / se); names(tv) <- paste0(nm, "_t")
  local <- sf::st_sf(cbind(coefs, ses, tv, local_r2 = local_r2, fitted = yhat,
                           residual = res), geometry = sf::st_geometry(data))
  ols <- lm.fit(X, y)
  structure(list(formula = formula, local = local, terms = nm, bandwidth = bandwidth,
                 adaptive = adaptive, kernel = kernel, criterion = criterion,
                 enp = trS, sigma2 = sigma2, rss = rss, AICc = aicc(rss, trS),
                 AICc_ols = aicc(sum(ols$residuals^2), p),
                 R2 = 1 - rss / sum((y - mean(y))^2),
                 global = stats::setNames(ols$coefficients, nm), n = n),
            class = "spat_gwr")
}

#' @export
print.spat_gwr <- function(x, ...) {
  cat("<Geographically weighted regression>\n")
  cat(sprintf("  Formula   : %s   n = %d\n", paste(deparse(x$formula), collapse = " "), x$n))
  cat(sprintf("  Kernel    : %s, %s bandwidth = %s (%s)\n", x$kernel,
              if (x$adaptive) "adaptive" else "fixed",
              if (x$adaptive) paste(x$bandwidth, "neighbours") else .fmt(x$bandwidth),
              x$criterion))
  cat(sprintf("  Effective number of parameters: %.2f\n", x$enp))
  cat(sprintf("  R2 = %.4f   AICc = %.3f (global OLS AICc = %.3f)\n", x$R2, x$AICc,
              x$AICc_ols))
  cat("  Summary of local coefficients (global OLS in last column):\n")
  loc <- sf::st_drop_geometry(x$local)[, x$terms, drop = FALSE]
  sm <- t(vapply(loc, function(v) stats::quantile(v, c(0, 0.25, 0.5, 0.75, 1)),
                 numeric(5)))
  sm <- cbind(sm, global = x$global[x$terms])
  colnames(sm) <- c("min", "q1", "median", "q3", "max", "global")
  print(signif(sm, 4))
  invisible(x)
}

#' @rdname spatML-plots
#' @export
plot.spat_gwr <- function(x, terms = NULL, ...) {
  terms <- terms %||% setdiff(x$terms, "Intercept")
  multi <- length(terms) > 1
  long <- do.call(rbind, lapply(terms, function(v) {
    val <- x$local[[v]]
    if (multi) val <- (val - mean(val)) / sd(val)
    sf::st_sf(term = v, value = val, geometry = sf::st_geometry(x$local))
  }))
  lab <- if (multi) "Standardised\nlocal\ncoefficient" else "Local\ncoefficient"
  long$term <- factor(long$term, levels = terms)
  poly <- .is_polygonal(long)
  p <- ggplot2::ggplot(long)
  p <- if (poly) {
    p + ggplot2::geom_sf(ggplot2::aes(fill = .data$value), colour = "grey40",
                         linewidth = 0.1) +
      ggplot2::scale_fill_viridis_c(name = lab)
  } else {
    p + ggplot2::geom_sf(ggplot2::aes(colour = .data$value), size = 2) +
      ggplot2::scale_colour_viridis_c(name = lab)
  }
  if (length(terms) > 1) p <- p + ggplot2::facet_wrap(~term)
  p + ggplot2::labs(title = "GWR local coefficients",
                    subtitle = if (length(terms) == 1) terms else NULL) +
    .theme_spat()
}
