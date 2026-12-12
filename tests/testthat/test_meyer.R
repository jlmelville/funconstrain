testfun <- meyer()
test_that("Gradient matches finite differences at the ill-scaled start", {
  expect_gfd(testfun, testfun$x0)
})
test_that("Off-start derivatives match finite differences", {
  par <- c(0.5, 1.2, 0.1)
  # A larger step avoids cancellation in the ill-scaled third gradient.
  expect_equal(
    gfd(par, testfun$fn, rel_eps = 1e-2),
    testfun$gr(par),
    tolerance = 1e-5
  )
  expect_hfd(testfun, par, tolerance = 1e-5)
  fg <- testfun$fg(par)
  expect_equal(fg$fn, testfun$fn(par))
  expect_equal(fg$gr, testfun$gr(par))
})
test_that("Hessian singular branch raises an error", {
  expect_error(
    testfun$he(c(1, 1, -50)),
    regexp = "^Hessian is undefined at this parameter value$"
  )
})
test_that("the stored Meyer solution retains enough digits for its scale", {
  # Cancellation in the first component amplifies rounding of the parameters.
  gradient <- testfun$gr(testfun$xmin)
  expect_true(all(abs(gradient) < c(0.05, 1e-6, 1e-5)))
  expect_equal(testfun$fmin, 87.94585517085, tolerance = 1e-11)
  expect_equal(testfun$fn(testfun$xmin), testfun$fmin, tolerance = 1e-10)
})
