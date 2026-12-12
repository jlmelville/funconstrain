testfun <- powell_bs()
test_that("Gradient matches finite differences when the first coordinate is zero", {
  expect_gfd(testfun, testfun$x0)
})
test_that("Off-start derivatives match finite differences", {
  par <- c(0.02, 0.8)
  expect_gfd(testfun, par, tolerance = 1e-6)
  expect_hfd(testfun, par, tolerance = 1e-5)
  fg <- testfun$fg(par)
  expect_equal(fg$fn, testfun$fn(par))
  expect_equal(fg$gr, testfun$gr(par))
})
test_that("Gradient is zero at stated minima", {
  expect_lt(max(abs(testfun$gr(testfun$xmin))), 1e-8)
})
test_that("Function value is correct at stated minima", {
  expect_lt(testfun$fn(testfun$xmin), 1e-24)
})
