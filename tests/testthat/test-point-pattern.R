pp <- spat_ppp(redwood_saplings, window = c(0, 1, 0, 1))

test_that("point pattern construction", {
  expect_s3_class(pp, "spat_ppp")
  expect_equal(pp$n, 62)
  expect_equal(pp$intensity, 62)
  expect_warning(spat_ppp(redwood_saplings, window = c(0, 0.5, 0, 1)), "outside")
  expect_error(spat_ppp(redwood_saplings, window = c(1, 0, 0, 1)), "window")
  expect_s3_class(plot(pp), "ggplot")
})

test_that("Clark-Evans test detects clustering", {
  ce <- spat_nearest(pp)
  expect_s3_class(ce, "htest")
  expect_equal(unname(ce$statistic), 0.61865, tolerance = 1e-4)
  expect_true(ce$p.value < 0.001)
})

test_that("Ripley's K is close to the theoretical value under CSR", {
  set.seed(10)
  csr <- spat_ppp(data.frame(x = runif(400), y = runif(400)), window = c(0, 1, 0, 1))
  rk <- spat_ripley(csr, r = c(0.05, 0.1), nsim = 0)
  expect_equal(rk$K, pi * c(0.05, 0.1)^2, tolerance = 0.15)
  rr <- spat_ripley(pp, nsim = 19, seed = 1)
  expect_true(any(rr$L > rr$L_hi))
  expect_s3_class(plot(rr), "ggplot")
})

test_that("kernel intensity integrates to about n with edge correction", {
  kd <- spat_kde(pp, bandwidth = 0.05, n = 100)
  cell <- (1 / 99)^2
  expect_equal(sum(kd$intensity) * cell, 62, tolerance = 0.05)
  expect_s3_class(plot(kd), "ggplot")
})
