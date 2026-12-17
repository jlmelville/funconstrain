psd_dense_oracle <- function(problem, par) {
  size <- problem$configuration$matrix_size
  rank <- problem$configuration$rank
  basis <- problem$data$basis
  values <- problem$data$eigenvalues
  factor <- matrix(par, nrow = size, ncol = rank)
  target <- tcrossprod(sweep(basis, 2L, sqrt(values), `*`))
  residual <- tcrossprod(factor) - target
  n <- length(par)

  hessian <- vapply(
    seq_len(n),
    function(column) {
      direction <- matrix(0, nrow = size, ncol = rank)
      direction[column] <- 1
      as.vector(
        direction %*%
          crossprod(factor) +
          factor %*%
            (crossprod(direction, factor) + crossprod(factor, direction)) -
          target %*% direction
      )
    },
    numeric(n)
  )

  list(
    fn = sum(residual * residual) / 4,
    gr = as.vector(residual %*% factor),
    he = hessian
  )
}

test_that("PSD factorization exposes its standalone contract", {
  problem <- psd_factorization()

  expect_identical(
    problem$configuration,
    list(matrix_size = 64L, rank = 4L, kappa = 10, seed = 101L, n = 256L)
  )
  expect_identical(dim(problem$data$basis), c(64L, 4L))
  expect_identical(length(problem$data$eigenvalues), 4L)
  expect_identical(length(problem$x0), 256L)
  expect_identical(length(problem$xmin), 256L)
  expect_identical(problem$fmin, 0)
})

test_that("PSD value, gradient, and Hessian match a dense oracle", {
  problem <- psd_factorization(matrix_size = 5, rank = 3, kappa = 25, seed = 17)
  par <- problem$x0 + sin(seq_along(problem$x0)) / 13
  expected <- psd_dense_oracle(problem, par)

  expect_equal(problem$fn(par), expected$fn, tolerance = 1e-14)
  expect_equal(problem$gr(par), expected$gr, tolerance = 1e-13)
  expect_equal(problem$he(par), expected$he, tolerance = 1e-13)
  expect_true(isSymmetric(problem$he(par)))
  expect_identical(
    problem$fg(par),
    list(fn = problem$fn(par), gr = problem$gr(par))
  )
})

test_that("PSD invariances and weak-mode diagnostics are visible", {
  problem <- psd_factorization(matrix_size = 6, rank = 2, kappa = 100, seed = 9)
  factor <- matrix(problem$xmin, nrow = 6L, ncol = 2L)
  angle <- 0.37
  rotation <- matrix(
    c(cos(angle), sin(angle), -sin(angle), cos(angle)),
    nrow = 2L
  )
  rotated <- as.vector(factor %*% rotation)

  expect_equal(problem$fn(rotated), problem$fn(problem$xmin), tolerance = 1e-28)
  expect_equal(
    problem$quality(rotated),
    problem$quality(problem$xmin),
    tolerance = 1e-13
  )
  expect_lt(problem$fn(problem$xmin), 1e-28)
  expect_lt(max(abs(problem$gr(problem$xmin))), 1e-14)

  skew <- matrix(c(0, 1, -1, 0), nrow = 2L)
  tangent <- as.vector(factor %*% skew)
  expect_lt(max(abs(problem$he(problem$xmin) %*% tangent)), 1e-13)

  omitted <- factor
  omitted[, 2L] <- 0
  omitted_quality <- problem$quality(as.vector(omitted))
  expected_product <- problem$data$eigenvalues[2L] /
    sqrt(sum(problem$data$eigenvalues^2))
  expect_equal(
    omitted_quality$relative_product_error,
    expected_product,
    tolerance = 1e-13
  )
  expect_equal(omitted_quality$max_relative_mode_error, 1, tolerance = 1e-13)
})

test_that("PSD generation is seeded and configuration-sensitive", {
  first <- psd_factorization(matrix_size = 5, rank = 2, seed = 41)
  repeated <- psd_factorization(matrix_size = 5, rank = 2, seed = 41)
  changed <- psd_factorization(matrix_size = 5, rank = 2, seed = 42)
  conditioned <- psd_factorization(
    matrix_size = 5,
    rank = 2,
    kappa = 100,
    seed = 41
  )

  expect_identical(first$x0, repeated$x0)
  expect_identical(first$xmin, repeated$xmin)
  expect_false(identical(first$x0, changed$x0))
  expect_false(identical(first$xmin, changed$xmin))
  expect_identical(first$data$basis, conditioned$data$basis)
  expect_false(identical(first$data$eigenvalues, conditioned$data$eigenvalues))
})

test_that("PSD validates controls", {
  bad_size <- list(1, 2.5, NA_real_, Inf, TRUE, 1 + 1i, "4", matrix(4))
  for (value in bad_size) {
    expect_error(psd_factorization(matrix_size = value), "matrix_size")
  }
  expect_error(psd_factorization(matrix_size = 4, rank = 1), "rank")
  expect_error(psd_factorization(matrix_size = 4, rank = 5), "rank")
  expect_error(psd_factorization(matrix_size = 4, rank = matrix(2)), "rank")
  expect_error(psd_factorization(kappa = 0.9), "kappa")
  expect_error(psd_factorization(kappa = Inf), "kappa")
  expect_error(psd_factorization(kappa = matrix(2)), "kappa")
  expect_error(
    psd_factorization(matrix_size = 50000, rank = 2),
    "target matrix dimension"
  )
})

test_that("PSD quality checks every mode and is independent of factor rotation", {
  p <- psd_factorization(matrix_size = 7, rank = 3, kappa = 1e6)
  q <- p$data$basis
  lambda <- p$data$eigenvalues
  expect_equal(crossprod(q), diag(3))
  expect_equal(lambda, c(1, 1e-3, 1e-6))
  expect_equal(sum(p$x0^2), sum(lambda))
  u <- matrix(p$xmin, 7)
  expect_equal(u, q %*% diag(sqrt(lambda)))
  rotation <- diag(3) - 2 * matrix(1 / 3, 3, 3)
  for (j in 2:3) {
    missing <- u
    missing[, j] <- 0
    score <- p$quality(c(missing %*% rotation))
    expect_equal(score$relative_product_error, lambda[j] / sqrt(sum(lambda^2)))
    expect_equal(score$max_relative_mode_error, 1, tolerance = 1e-9)
  }
  # A sideways error affects the action on a mode even when its
  # Rayleigh quotient stays unchanged.
  u[, 3] <- u[, 3] + 0.5 * sqrt(lambda[3]) * q[, 1]
  expect_equal(p$quality(c(u))$max_relative_mode_error, 0.5, tolerance = 1e-9)
})
