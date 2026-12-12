testfun <- brown_den()

test_that("Off-start derivatives match finite differences", {
  par <- c(1, 0.5, 0.2, -0.3)
  expect_gfd(testfun, par, tolerance = 1e-6)
  expect_hfd(testfun, par, tolerance = 1e-5)
  fg <- testfun$fg(par)
  expect_equal(fg$fn, testfun$fn(par))
  expect_equal(fg$gr, testfun$gr(par))
})
test_that("Gradient is zero at stated minima", {
  expect_lt(max(abs(testfun$gr(testfun$xmin))), 1e-7)
})
test_that("Function value is correct at stated minima", {
  expect_equal(testfun$fn(testfun$xmin), 85822.201626356, tolerance = 1e-12)
  expect_equal(testfun$fmin, testfun$fn(testfun$xmin), tolerance = 1e-12)
})
