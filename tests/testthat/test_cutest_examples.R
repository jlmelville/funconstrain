test_that("HIMMELBB includes both cross terms of the product rule", {
  p <- funconstrain_problem("himmelbb")
  expect_identical(p$x0, c(-1.2, 1))
  x <- c(0.5, 0.5)
  # The SIF residual's missing y*(1-x)*r_x changes H[1,1] by 31/8192.
  expected <- c(-0.067626953125, 0.003662109375)
  expect_identical(p$he(x)[, 1], expected)
  expect_identical(p$hvp(x, c(1, 0)), expected)
  for (z in list(x, c(-0.3, 1.1), c(0.2, 0.7))) {
    expect_identical(p$fg(z), list(fn = p$fn(z), gr = p$gr(z)))
    expect_gfd(p, z)
    expect_hfd(p, z)
  }
  expect_identical(p$reference$fmin$status, "applicable")
  expect_identical(p$reference$xmin$status, "applicable")
  expect_identical(p$fn(p$reference$xmin$value), 0)
  expect_identical(p$fn(c(0.5, 1 - 0.5^6)), 0)
  expect_equal(p$he(c(0, 0)), matrix(0, 2, 2))
})

test_that("COSINE overlaps adjacent terms and reaches its lower bound", {
  p <- cosine()
  expect_identical(p$x0(3), rep(1, 3))
  expect_equal(p$fn(c(1, 2, 3)), 1 + cos(2.5))
  expect_equal(p$he(c(1, 2)), matrix(c(-4, 1, 1, -0.25), 2))
  expect_equal(p$fn(rep(0.25 + sqrt(pi + 1 / 16), 4)), -3)
})

test_that("TOINTGSS distributes local curvature over consecutive triples", {
  p <- tointgss()
  expect_identical(p$x0(4), rep(3, 4))
  expect_equal(p$fn(p$x0(4)), 28)
  expect_equal(p$fn(c(2, 2, 0)), 10)
  expect_equal(p$fn(c(1, 0, 0)), 10 * (2 - exp(-10)))
  # At zero the two differences each contribute 100 on the diagonal.
  expect_equal(diag(p$he(numeric(4))), c(100, 200, 102, 2))
  expect_equal(p$hvp(numeric(4), rep(1, 4)), c(0, 0, 2, 2))
})

test_that("SINQUAD leaves its interior terms unsquared", {
  p <- sinquad()
  expect_identical(p$x0(3), rep(0.1, 3))
  expect_equal(p$fn(c(1, 0, 1)), -1 - sin(1))
  expect_equal(p$gr(c(1, 0, 1)), c(-2, cos(1), -cos(1)))
  expect_equal(p$he(c(1, 0, 1))[, 3], c(-8, -sin(1), 8 + sin(1)))
  expect_equal(p$fg(c(0.5, 1)), list(fn = 0.625, gr = c(-2, 3)))
})

test_that("QING has independent signs at its minima and a maximum at zero", {
  p <- qing()
  expect_identical(p$x0(3), rep(1, 3))
  expect_equal(p$fn(c(-1, sqrt(2), -sqrt(3))), 0)
  expect_equal(p$fn(p$x0(3)), 5)
  expect_identical(p$gr(numeric(3)), numeric(3))
  expect_identical(p$hvp(numeric(3), 1:3), c(-4, -16, -36))
  expect_identical(p$he(0), matrix(-4, 1, 1))
})

test_that("MSQRTBLS fills by rows and perturbs the zeroed entry too", {
  p <- funconstrain_problem("msqrtbls", n = 49)
  s <- matrix(sin((1:49)^2), nrow = 7, byrow = TRUE)
  b <- s
  b[3, 1] <- 0
  expect_equal(matrix(p$x0, 7, byrow = TRUE), b - 0.8 * s)
  expect_equal(p$fn(as.vector(t(-b))), 0)
  x <- matrix(cos(1:49), 7)
  target <- b %*% b
  expect_equal(p$fn(as.vector(t(x))), sum((x %*% x - target)^2))
  # At zero the residual Jacobian vanishes, but the Hessian does not.
  expect_equal(
    p$hvp(numeric(49), as.vector(diag(7))),
    -4 * as.vector(t(target))
  )
})

test_that("TOINTGOR weights all 50 variables and 33 balances", {
  p <- funconstrain_problem("tointgor")
  expect_identical(p$x0, numeric(50))
  expect_identical(p$reference$fmin$status, "applicable")
  expect_identical(p$reference$xmin$status, "unavailable")
  expect_null(p$reference$xmin$value)
  expect_identical(p$reference$xmin$reason, "no_stored_reference")

  # Native CUTEst values. The second point uses both branches of b(t).
  expect_equal(p$fn(p$x0), 5073.786371010433, tolerance = 1e-12)
  i <- 1:50
  x <- 4.2 * sin(i * 1.345) + 2.1 * cos(i * 0.42)
  v <- sin(i * 0.64) + cos(i * 1.87)
  expect_equal(p$fn(x), 10775.34793361272, tolerance = 1e-12)
  expect_equal(sum(v * p$gr(x)), -418.497387168344, tolerance = 1e-12)
  expect_equal(sum(v * p$hvp(x, v)), 1628.202294450668, tolerance = 1e-12)
  expect_identical(p$fg(x), list(fn = p$fn(x), gr = p$gr(x)))
  expect_gfd(p, x)
  expect_hfd(p, x, rel_eps = 1e-5)

  # Only the first balance couples x1 and x31, with t = x1 - x31 + 5.
  x <- numeric(50)
  x[31] <- 5
  expect_equal(p$he(x)[1, 31], 0)
  x[31] <- 6
  expect_equal(p$he(x)[1, 31], -2)
})

test_that("BROYDN7D pairs opposite halves and adds coincident bands", {
  p <- broydn7d()
  expect_identical(p$x0(), rep(1, 100))
  expect_equal(p$fn(p$x0()), 99 + 50 * 2^(7 / 3))
  x <- c(1, -2, 3, 4)
  r <- c(6, -20, -14, -22)
  expect_equal(p$fn(x), sum(abs(c(r, 4, 2))^(7 / 3)))
  # The second superdiagonal also spans half of this vector.
  expect_equal(p$he(x)[1, 3], (28 / 9) * (2 * 20^(1 / 3) + 4^(1 / 3)))
})

test_that("DIXMAANL uses squared weights only on the quadratic terms", {
  p <- dixmaanl()
  expect_identical(p$x0(), rep(2, 90))
  w <- ((1:90) / 90)^2
  expected <- 1 + 4 * sum(w) + 0.26 * (89 * 144 + 60 * 64 + 4 * sum(w[1:30]))
  expect_equal(p$fn(p$x0()), expected)
  h <- p$he(numeric(90))
  expect_equal(diag(h), 2 * w)
  expect_equal(h[cbind(1:30, 61:90)], 0.26 * w[1:30])
  # At n = 3 the adjacent and block interactions involve the same pairs.
  expect_equal(p$he(1:3)[1, 2], 0.26 * (4 * 6 * 5 + 8 * 2^3))
})
