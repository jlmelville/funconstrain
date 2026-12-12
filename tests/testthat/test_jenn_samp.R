testfun <- jenn_samp(m = 10)
test_that("Off-start derivatives match finite differences", {
  par <- c(0.1, 0.2)
  expect_gfd(testfun, par, tolerance = 1e-6)
  expect_hfd(testfun, par, tolerance = 1e-5)
  fg <- testfun$fg(par)
  expect_equal(fg$fn, testfun$fn(par))
  expect_equal(fg$gr, testfun$gr(par))
})
test_that("Gradient is zero at stated minima", {
  gr0 <- testfun$gr(testfun$xmin)
  expect_lt(max(abs(gr0)), 1e-8)
})
test_that("Function value is correct at stated minima", {
  expect_equal(testfun$fn(testfun$xmin), 124.362182355615, tolerance = 1e-12)
  expect_equal(testfun$fmin, testfun$fn(testfun$xmin), tolerance = 1e-12)
})
