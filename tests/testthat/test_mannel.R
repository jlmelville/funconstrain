test_that("Mannel's paper and sine starts share the same problem", {
  paper <- mannel()
  varied <- mannel(start = "sine")
  b <- rep(c(1, -1, 0), 100)
  expect_identical(paper$configuration, list(n = 300L, start = "paper"))
  expect_identical(paper$data$b, b)
  expect_identical(paper$x0, b)
  expect_identical(paper$xmin, rep(c(0.01, -1, 0), 100))
  expect_identical(paper$fmin, 49.5)
  expect_equal(paper$fn(b), 4950, tolerance = 1e-13)
  expect_identical(paper$gr(b), rep(c(99, 0, 0), 100))
  expect_identical(varied$x0, sin(1:300))
  expect_identical(varied$xmin, paper$xmin)
  expect_identical(varied$fg(b), paper$fg(b))
})

test_that("Mannel agrees with the defining penalty across sign changes", {
  p <- mannel(6)
  x <- c(-2, 1, 0.5, 1, -2, -0.25)
  residual <- x - rep(c(1, -1, 0), 2)
  positive <- pmax(0, x)
  value <- sum(residual^2) / 2 + 99 / 2 * sum(positive^2)
  expect_equal(p$fmin, 0.99)
  expect_equal(p$fn(x), value, tolerance = 1e-14)
  expect_equal(p$gr(x), residual + 99 * positive)
  expect_equal(p$he(x), diag(c(1, 100, 100, 100, 1, 1)))
  expect_equal(
    p$quality(x),
    list(objective_gap = value - 0.99, zero_block_error = 0.5)
  )
})

test_that("Mannel uses the right-hand curvature at zero", {
  p <- mannel(3)
  x <- numeric(3)
  v <- c(1, 2, 3)
  step <- 2^-20
  expect_identical(p$gr(x), c(-1, 1, 0))
  expect_identical((p$gr(x) - p$gr(x - step * v)) / step, v)
  right <- (p$gr(x + step * v) - p$gr(x)) / step
  expect_identical(right, 100 * v)
  expect_identical(p$he(x), diag(rep(100, 3)))
  expect_identical(p$hvp(x, -v), -right)

  # A small displacement can be invisible after adding back the minimum.
  x <- p$xmin + c(0, 0, 1e-12)
  expect_identical(p$fn(x), p$fmin)
  expect_equal(p$quality(x)$objective_gap / 1e-24, 50)
  expect_identical(p$quality(x)$zero_block_error, 1e-12)
})

test_that("Mannel requires complete triples and a known start", {
  for (n in list(0, 4, 6.5, 2^31, matrix(3))) {
    expect_error(mannel(n), "n must|n is")
  }
  expect_error(mannel(start = "other"), "paper.*sine")
})
