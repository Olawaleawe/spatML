nc <- nc_sids
nc$rate <- 1000 * nc$SID74 / nc$BIR74

test_that("neighbours and weights are constructed correctly", {
  nb <- spat_neighbors(nc, "queen")
  expect_s3_class(nb, "spat_nb")
  expect_equal(sum(lengths(nb)), 490)
  rook <- spat_neighbors(nc, "rook")
  expect_true(sum(lengths(rook)) <= 490)
  w <- spat_weights(nb)
  expect_equal(unname(vapply(w$weights, sum, numeric(1))), rep(1, 100))
  wb <- spat_weights(nb, "B")
  expect_equal(sum(unlist(wb$weights)), 490)
  wc <- spat_weights(nb, "C")
  expect_equal(sum(unlist(wc$weights)), 100)
  expect_equal(dim(as.matrix(w)), c(100L, 100L))
  knn <- spat_neighbors(meuse_soil, "knn", k = 4)
  expect_true(all(lengths(knn) == 4))
  sym <- spat_neighbors(meuse_soil, "knn", k = 4, symmetric = TRUE)
  expect_true(all(lengths(sym) >= 4))
  dd <- spat_neighbors(meuse_soil, "distance", d = 250)
  expect_s3_class(dd, "spat_nb")
  expect_error(spat_neighbors(meuse_soil, "queen"), "polygon")
  expect_warning(spat_weights(spat_neighbors(meuse_soil, "distance", d = 1)),
                 "without neighbours")
})

test_that("global Moran's I matches spdep", {
  skip_if_not_installed("spdep")
  w <- spat_weights(spat_neighbors(nc))
  lw <- spdep::nb2listw(spdep::poly2nb(nc), style = "W")
  mi <- spat_moran(nc, w, var = "rate", nsim = 0)
  ref <- spdep::moran.test(nc$rate, lw)
  expect_equal(mi$I, unname(ref$estimate[1]))
  expect_equal(mi$variance, unname(ref$estimate[3]))
  expect_equal(mi$z, unname(ref$statistic))
  refn <- spdep::moran.test(nc$rate, lw, randomisation = FALSE)
  min <- spat_moran(nc$rate, w, nsim = 0, assumption = "normality")
  expect_equal(min$variance, unname(refn$estimate[3]))
})

test_that("Moran permutation test is reproducible", {
  a <- spat_moran(nc, var = "rate", nsim = 99, seed = 3)
  b <- spat_moran(nc, var = "rate", nsim = 99, seed = 3)
  expect_identical(a$sim, b$sim)
  expect_true(a$p_sim < 0.05)
  expect_s3_class(plot(a), "ggplot")
  expect_s3_class(spat_moran_plot(nc, var = "rate"), "ggplot")
})

test_that("local Moran's I matches spdep", {
  skip_if_not_installed("spdep")
  w <- spat_weights(spat_neighbors(nc))
  lw <- spdep::nb2listw(spdep::poly2nb(nc), style = "W")
  lt <- spat_local(nc, w, var = "rate", nsim = 0)
  ref <- spdep::localmoran(nc$rate, lw, conditional = FALSE)
  expect_equal(lt$Ii, as.numeric(ref[, 1]))
  expect_equal(lt$Var_Ii, as.numeric(ref[, 3]))
  lc <- spat_local(nc, w, var = "rate", nsim = 0, variance = "conditional")
  refc <- spdep::localmoran(nc$rate, lw)
  expect_equal(lc$Var_Ii, as.numeric(refc[, 3]))
})

test_that("local Moran permutation inference and clusters", {
  lt <- spat_local(nc, var = "rate", nsim = 99, seed = 1)
  expect_s3_class(lt, "spat_local")
  expect_s3_class(lt, "sf")
  expect_true(all(lt$p_sim > 0 & lt$p_sim <= 1))
  expect_true(all(levels(lt$cluster) %in% c("High-High", "Low-Low", "High-Low",
                                             "Low-High", "Not significant")))
  expect_s3_class(plot(lt), "ggplot")
  num <- spat_local(nc$rate, spat_weights(spat_neighbors(nc)), nsim = 0)
  expect_s3_class(num, "data.frame")
})

test_that("Getis-Ord statistics match spdep", {
  skip_if_not_installed("spdep")
  nb <- spat_neighbors(nc)
  snb <- spdep::poly2nb(nc)
  g <- spat_getis(nc, spat_weights(nb, "B"), var = "rate")
  ref <- spdep::localG(nc$rate, spdep::nb2listw(spdep::include.self(snb), style = "B"))
  expect_equal(g$Gi_z, as.numeric(ref))
  g0 <- spat_getis(nc, spat_weights(nb, "B"), var = "rate", star = FALSE)
  ref0 <- spdep::localG(nc$rate, spdep::nb2listw(snb, style = "B"))
  expect_equal(g0$Gi_z, as.numeric(ref0))
  expect_s3_class(plot(g), "ggplot")
})

test_that("disease mapping and empirical Bayes smoothing", {
  dm <- spat_disease(nc, "SID74", population = "BIR74")
  expect_equal(sum(dm$expected), sum(nc$SID74))
  expect_true(all(dm$smr_lower <= dm$smr & dm$smr <= dm$smr_upper))
  expect_true(var(dm$eb_rr) < var(dm$smr))
  expect_true(all(dm$shrinkage >= 0 & dm$shrinkage <= 1))
  skip_if_not_installed("spdep")
  ref <- spdep::EBest(nc$SID74, nc$BIR74)
  expect_equal(dm$eb_rr, ref$estmm * sum(nc$BIR74) / sum(nc$SID74))
})

test_that("local smoothing and spatial lag", {
  dl <- spat_disease(nc, "SID74", population = "BIR74", smooth = "local")
  expect_true(all(is.finite(dl$eb_rr)))
  expect_s3_class(plot(dl), "ggplot")
  w <- spat_weights(spat_neighbors(nc))
  lg <- spat_lag(nc, w, var = "rate")
  nb1 <- w$neighbours[[1]]
  expect_equal(lg[1], mean(nc$rate[nb1]))
})
