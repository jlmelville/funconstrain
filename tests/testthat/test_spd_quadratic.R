test_that("diagonal quadratics reproduce both two-dimensional starts", {
  p <- spd_quadratic(n = 2, kappa = 1e6)
  expect_identical(p$x0, c(1, 1e-6))
  expect_identical(p$gr(p$x0), c(1, 1))
  expect_identical(p$fn(p$x0), (1 + 1e-6) / 2)
  expect_identical(p$he(p$x0), diag(c(1, 1e6)))

  k <- 2^30
  q <- spd_quadratic(n = 2, kappa = k, g0 = c(1, 1 / sqrt(k)))
  expect_identical(q$x0, c(1, k^(-3 / 2)))
  expect_identical(q$gr(q$x0), c(1, 2^-15))
  expect_identical(q$he(q$x0), diag(c(1, k)))
  expect_identical(q$hvp(q$xmin, q$x0), q$gr(q$x0))
  expect_identical(q$xmin, c(0, 0))
  expect_identical(q$fmin, 0)
})

test_that("spectrum spacing preserves the endpoints and gradient components", {
  g0 <- c(-2, 0, 1, 3)
  for (spectrum in list("geometric", "linear", c(0, 1, 0.5, 1))) {
    p <- spd_quadratic(4, kappa = 64, spectrum = spectrum, g0 = g0)
    expected <- if (is.numeric(spectrum)) {
      c(1, 64, 8, 64)
    } else {
      switch(spectrum, geometric = c(1, 4, 16, 64), linear = c(1, 22, 43, 64))
    }
    expect_equal(p$data$eigenvalues, expected, tolerance = 1e-14)
    expect_equal(p$x0, g0 / expected, tolerance = 1e-14)
    expect_equal(p$gr(p$x0), g0, tolerance = 1e-14)
    expect_identical(p$configuration$spectrum, spectrum)
  }
})

test_that("rotating the eigenvectors carries the gradient and start with them", {
  g0 <- c(2, -3, 0, 4, 1)
  p <- spd_quadratic(5, kappa = 16, angle = atan2(3, 4), g0 = g0)
  # Columns are the eigenvectors. The middle coordinate is unchanged.
  # fmt: skip
  basis <- rbind(
    c(4, 0, 0,  0, -3),
    c(0, 4, 0, -3,  0),
    c(0, 0, 5,  0,  0),
    c(0, 3, 0,  4,  0),
    c(3, 0, 0,  0,  4)
  ) / 5
  lambda <- c(1, 2, 4, 8, 16)
  h <- basis %*% diag(lambda) %*% t(basis)
  expect_equal(p$x0, c(basis %*% (g0 / lambda)), tolerance = 1e-14)
  expect_equal(p$gr(p$x0), c(basis %*% g0), tolerance = 1e-14)
  x <- c(1, 3, 2, -1, 4)
  gr <- c(h %*% x)
  expect_equal(p$fn(x), sum(x * gr) / 2, tolerance = 1e-14)
  expect_equal(p$gr(x), gr, tolerance = 1e-14)
  expect_equal(p$he(x), h, tolerance = 1e-14)
  expect_equal(p$hvp(p$xmin, x), gr, tolerance = 1e-14)
  expect_equal(
    p$quality(x),
    list(distance = sqrt(sum(x^2)), gradient_norm = sqrt(sum(gr^2))),
    tolerance = 1e-14
  )
})

test_that("quadratic controls match the requested dimension and condition", {
  expect_error(spd_quadratic(1), "n is")
  expect_error(spd_quadratic(2.5), "n must")
  expect_error(spd_quadratic(kappa = 0.5), "kappa")
  expect_error(spd_quadratic(angle = Inf), "angle")
  expect_error(spd_quadratic(spectrum = "other"), "geometric.*linear")
  for (bad in list(c(1, 2), c(1, NA, 0), matrix(1:3))) {
    expect_error(spd_quadratic(3, g0 = bad), "g0")
    expect_error(spd_quadratic(3, spectrum = bad), "spectrum")
  }
  expect_error(spd_quadratic(3, spectrum = c(0, 0, 0.5)), "maximum 1")
  expect_error(spd_quadratic(3, spectrum = c(-1, 0, 1)), "minimum 0")
})
