testfun <- brown_al()
min_x12 <- rep(1, 12)
min_fx12 <- 0

test_that("Gradient is zero at stated minima", {
  expect_equal(testfun$gr(min_x12), rep(0, 12), tolerance = 1e-6)
})
test_that("Function value is correct at stated minima", {
  expect_equal(testfun$fn(min_x12), min_fx12, tolerance = 1e-6)
})

test_that("the stationary point with unit objective admits descent", {
  for (n in c(3, 12)) {
    saddle <- c(rep(0, n - 1), n + 1)
    expect_equal(testfun$gr(saddle), rep(0, n))
    expect_equal(testfun$fn(saddle), 1)
    expect_lt(testfun$fn(c(rep(0.1, n - 1), n + 1 - 0.1 * n)), 1)
  }
})

test_that("Product residual gradient handles negative products and zeros", {
  cases <- list(
    negative_product = list(
      par = c(-1, 2, 3),
      expected = c(-84, 48, 30)
    ),
    one_zero = list(
      par = c(0, 2, 3),
      expected = c(-2, 14, 8)
    ),
    multiple_zeros = list(
      par = c(0, 0, 3),
      expected = c(-6, -6, -4)
    )
  )

  for (case_name in names(cases)) {
    case <- cases[[case_name]]
    actual <- testfun$gr(case$par)
    fg <- testfun$fg(case$par)

    expect_equal(actual, case$expected, info = case_name)
    expect_equal(fg$gr, actual)
    expect_equal(fg$fn, testfun$fn(case$par))
    expect_gfd(testfun, case$par, tolerance = 1e-6)
  }
})
