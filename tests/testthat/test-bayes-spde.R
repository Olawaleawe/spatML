nc <- nc_sids
E <- nc$BIR74 * sum(nc$SID74) / sum(nc$BIR74)

test_that("scaled ICAR has unit geometric mean variance", {
  A <- spatML:::.adjacency(spat_neighbors(nc), nrow(nc))
  sc <- spatML:::.scaled_icar(A)
  e <- eigen(sc$Q, symmetric = TRUE)
  keep <- e$values > 1e-8
  ginv <- e$vectors[, keep] %*% (t(e$vectors[, keep]) / e$values[keep])
  expect_equal(exp(mean(log(diag(ginv)))), 1, tolerance = 1e-8)
  expect_equal(max(sc$components), 1)
})

test_that("BYM2 native engine fits and agrees with an MRF GAM", {
  fit <- spat_bym2(SID74 ~ nwprop74, nc, population = "BIR74", seed = 1, nsamp = 300)
  expect_s3_class(fit, "spat_bym2")
  expect_equal(nrow(fit$hyper), 3)
  expect_true(fit$fixed$mean[2] > 0)
  expect_true(all(fit$areas$rr_lower <= fit$areas$rr_median &
                    fit$areas$rr_median <= fit$areas$rr_upper))
  expect_true(all(fit$areas$prob_exceed >= 0 & fit$areas$prob_exceed <= 1))
  expect_output(print(fit), "BYM2")
  for (tp in c("rr", "exceedance", "effect", "uncertainty")) {
    expect_s3_class(plot(fit, type = tp), "ggplot")
  }
  skip_if_not_installed("mgcv")
  id <- factor(seq_len(nrow(nc)))
  nbl <- lapply(unclass(spat_neighbors(nc)), as.integer)
  attributes(nbl) <- list(names = levels(id))
  dd <- data.frame(y = nc$SID74, x = nc$nwprop74, id = id, id2 = id, E = E)
  m <- mgcv::gam(y ~ x + s(id, bs = "mrf", xt = list(nb = nbl)) + s(id2, bs = "re") +
                   offset(log(E)), family = stats::poisson(), data = dd, method = "REML")
  expect_gt(stats::cor(exp(stats::predict(m)) / E, fit$areas$rr_median), 0.98)
})

test_that("BYM2 collapses to the Poisson GLM without extra variation", {
  set.seed(3)
  d <- nc
  d$E2 <- 20
  d$y0 <- stats::rpois(nrow(d), 20 * exp(0.2))
  f0 <- spat_bym2(y0 ~ 1, d, expected = "E2", seed = 1, nsamp = 200)
  expect_lt(f0$hyper$mode[1], 0.15)
  expect_equal(f0$fixed$mean, log(sum(d$y0) / sum(d$E2)), tolerance = 0.01)
})

test_that("Besag, iid and binomial variants", {
  fb <- spat_bym2(SID74 ~ 1, nc, expected = NULL, population = "BIR74", model = "besag",
                  nsamp = 200, seed = 1)
  fi <- spat_bym2(SID74 ~ 1, nc, population = "BIR74", model = "iid", nsamp = 200, seed = 1)
  expect_equal(nrow(fb$hyper), 2)
  expect_true(is.finite(fb$waic) && is.finite(fi$waic))
  d <- nc
  d$trials <- d$BIR74
  fbin <- spat_bym2(SID74 ~ nwprop74, d, trials = "trials", family = "binomial",
                    nsamp = 200, seed = 1)
  expect_true(all(fbin$areas$prob_mean > 0 & fbin$areas$prob_mean < 0.02))
  expect_error(spat_bym2(SID74 ~ 1, nc), "expected")
  expect_error(spat_bym2(SID74 ~ 1, nc, population = "BIR74", engine = "inla"),
               if (requireNamespace("INLA", quietly = TRUE)) NA else "INLA")
})

test_that("SPDE mesh finite element matrices are consistent", {
  mesh <- spat_mesh(meuse_soil, max_edge = 200)
  g <- mesh$grid
  expect_equal(sum(Matrix::diag(mesh$C)), (g$nx - 1) * (g$ny - 1) * g$h^2)
  expect_lt(max(abs(Matrix::rowSums(mesh$G))), 1e-8)
  A <- spatML:::.mesh_A(mesh, sf::st_coordinates(meuse_soil))
  expect_equal(as.numeric(Matrix::rowSums(A)), rep(1, nrow(meuse_soil)))
  expect_equal(as.numeric(A %*% mesh$loc[, 1]), meuse_soil$x)
  expect_s3_class(plot(mesh), "ggplot")
  expect_error(spatML:::.mesh_A(mesh, cbind(0, 0)), "outside")
})

test_that("SPDE model agrees with Matern kriging", {
  mesh <- spat_mesh(meuse_soil, max_edge = 150)
  nd <- meuse_grid[seq(1, nrow(meuse_grid), by = 10), ]
  fit <- spat_spde(log(zinc) ~ sqrt(dist), meuse_soil, mesh = mesh, newdata = nd)
  expect_s3_class(fit, "spat_spde")
  expect_true(all(fit$params$estimate > 0))
  expect_true(fit$fixed$estimate[2] < 0)
  expect_true(all(fit$prediction$se > 0))
  expect_s3_class(plot(fit), "ggplot")
  expect_s3_class(plot(fit, what = "se"), "ggplot")
  skip_if_not_installed("gstat")
  pr <- fit$params$estimate
  vm <- gstat::vgm(pr[2]^2, "Mat", pr[1] / sqrt(8), pr[3]^2, kappa = 1)
  uk <- gstat::krige(log(zinc) ~ sqrt(dist), meuse_soil, nd, vm, debug.level = 0)
  expect_gt(stats::cor(uk$var1.pred, fit$prediction$pred), 0.995)
})
