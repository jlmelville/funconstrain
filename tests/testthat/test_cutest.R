test_that("collection names are exact", {
  for (bad in list(
    "cut",
    "MGH",
    "scalable",
    NA_character_,
    NULL,
    c("mgh", "cutest")
  )) {
    expect_error(funconstrain_catalog(bad), "collection")
  }
  expect_error(funconstrain_problem("DIXON3DQ"), "exact name")
})

cutest_min_n <- c(
  dixon3dq = 2L,
  arwhead = 2L,
  bdqrtic = 5L,
  curly10 = 1L,
  curly20 = 1L,
  curly30 = 1L,
  extrosnb = 2L
)

test_that("CUTEst reports only defined residual counts and no MGH numbers", {
  catalog <- funconstrain_catalog("cutest")
  expect_named(catalog, names(funconstrain_catalog()))
  expect_setequal(catalog$name, names(cutest_min_n))
  expect_identical(catalog$number, rep(NA_integer_, nrow(catalog)))
  expect_identical(catalog$n_default, rep(100L, nrow(catalog)))
  expect_false(any(catalog$m_configurable))
  counts <- setNames(catalog$m_default, catalog$name)
  expect_identical(counts[["dixon3dq"]], 100L)
  expect_identical(counts[["bdqrtic"]], 192L)
  expect_identical(counts[["extrosnb"]], 100L)
  for (name in names(cutest_min_n)) {
    m <- switch(name, dixon3dq = 9L, bdqrtic = 10L, extrosnb = 9L, NA_integer_)
    p <- funconstrain_problem(name, n = 9)
    expect_identical(p$configuration$effective, list(n = 9L, m = m))
    if (is.na(m)) {
      expect_identical(counts[[name]], NA_integer_)
      expect_error(funconstrain_problem(name, n = 9, m = 10), "m is undefined")
    } else {
      explicit <- funconstrain_problem(name, n = 9, m = m)
      expect_identical(explicit$configuration$requested, list(n = 9L, m = m))
      expect_error(funconstrain_problem(name, n = 9, m = m + 1), "m is outside")
    }
  }
})

test_that("raw CUTEst callbacks vary in size while resolved ones stay pinned", {
  for (name in names(cutest_min_n)) {
    n <- cutest_min_n[[name]]
    raw <- get_problem_factory(name)()
    p <- funconstrain_problem(name, n = n)
    short <- numeric(n - 1L)
    long <- raw$x0(n + 1L)
    expect_identical(raw$x0(n), p$x0)
    expect_error(raw$x0(n - 1L), "n is outside")
    expect_error(funconstrain_problem(name, n = n - 1L), "n is outside")
    expect_error(raw$x0(5.5), "whole-number")
    for (callback in c("fn", "gr", "fg", "he")) {
      expect_error(raw[[callback]](short), "n is outside")
      expect_error(p[[callback]](long), "length")
      expect_equal(p[[callback]](p$x0), raw[[callback]](p$x0))
    }
    expect_error(raw$hvp(short, short), "n is outside")
    expect_error(p$hvp(long, long), "length")
    expect_error(p$hvp(p$x0, long), "v must be")
    expect_equal(p$hvp(p$x0, 1:n), raw$hvp(p$x0, 1:n))
  }
})

test_that("CUTEst derivatives agree with differences and matrix products", {
  for (name in names(cutest_min_n)) {
    minimum <- cutest_min_n[[name]]
    # Include more than one full window even for CURLY30.
    for (n in c(minimum, minimum + 1L, 34L)) {
      p <- funconstrain_problem(name, n = n)
      x <- sin(seq_len(n) * 0.73)
      x[n %/% 2L + 1L] <- 0
      v <- cos(seq_len(n) * 0.51)
      expect_identical(p$fg(x), list(fn = p$fn(x), gr = p$gr(x)))
      expect_gfd(p, x)
      expect_hfd(p, x, rel_eps = 1e-5)
      h <- 1e-5
      fd <- (p$gr(x + h * v) - p$gr(x - h * v)) / (2 * h)
      expect_equal(p$hvp(x, v), fd, tolerance = 1e-7, info = name)
      expect_equal(p$hvp(x, v), as.vector(p$he(x) %*% v), info = name)
      expect_equal(p$hvp(numeric(n), 1:n), as.vector(p$he(numeric(n)) %*% 1:n))
    }
  }
})

test_that("DIXON3DQ leaves the first coordinate uncoupled", {
  p <- funconstrain_problem("dixon3dq", n = 4)
  x <- c(1, 2, 4, 8)
  expect_equal(p$fg(x), list(fn = 69, gr = c(0, -4, -4, 22)))
  expect_equal(p$he(x)[1, ], c(2, 0, 0, 0))
  expect_equal(p$hvp(x, 1:4), as.vector(p$he(x) %*% 1:4))
  expect_gfd(p, x)
  expect_hfd(p, x)

  raw <- dixon3dq()
  expect_identical(raw$x0(2), c(-1, -1))
  expect_equal(raw$fg(c(3, -2)), list(fn = 13, gr = c(4, -6)))
  expect_equal(raw$he(1:2), 2 * diag(2))
  expect_equal(raw$hvp(1:2, 3:4), c(6, 8))
})

test_that("ARWHEAD accumulates the last row and preserves small objectives", {
  raw <- arwhead()
  expect_identical(raw$x0(3), c(1, 1, 1))
  x <- c(-2, 3, -1)
  expect_equal(raw$gr(x), c(-44, 116, -60))
  expect_equal(raw$he(x)[3, ], c(16, -24, 76))

  n <- 5000L
  p <- funconstrain_problem("arwhead", n)
  t <- 2^-27
  x <- c(rep(1, n - 1L), t)
  expected <- (n - 1) * (t^4 + 2 * t^2)
  joint <- p$fg(x)
  expect_gt(joint$fn, 0)
  expect_lt(abs(joint$fn / expected - 1), 1e-12)
  expect_identical(p$fn(x), joint$fn)
  expect_equal(joint$gr[n], 4 * (n - 1) * t * (1 + t^2))
  expect_identical(p$gr(x), joint$gr)
})

test_that("BDQRTIC shares the final coordinate across overlapping windows", {
  p <- bdqrtic()
  expect_identical(p$x0(5), rep(1, 5))
  expect_equal(p$fn(1:5), 1 + 225^2)
  expect_equal(p$gr(1:5), c(908, 3600, 8100, 14400, 22500))
  expect_equal(p$fn(1:6), 1 + 25 + 280^2 + 350^2)
  expect_equal(p$gr(1:6)[6], 20 * 6 * (280 + 350))
})

test_that("CURLY includes the width endpoint and every shortened tail", {
  for (k in c(10L, 20L, 30L)) {
    n <- k + 3L
    p <- funconstrain_problem(paste0("curly", k), n)
    expect_equal(p$x0, 1e-4 * seq_len(n) / (n + 1))
    x <- seq_len(n) / n
    q <- vapply(seq_len(n), function(i) sum(x[i:min(i + k, n)]), numeric(1))
    expect_equal(p$fn(x), sum(q^4 - 20 * q^2 - 0.1 * q))
    # At zero each window contributes -40 to all its Hessian entries.
    h <- p$he(numeric(n))
    expect_equal(h[1, ], c(rep(-40, k + 1L), 0, 0))
    expect_equal(h[n, n], -40 * (k + 1))
  }
})

test_that("EXTROSNB links every adjacent pair with one penalty at the start", {
  raw <- extrosnb()
  expect_identical(raw$x0(3), rep(-1, 3))
  expect_equal(raw$fg(c(2, 3)), rosen()$fg(c(2, 3)))

  p <- funconstrain_problem("extrosnb", n = 3)
  # Successive differences are -1 and -4. Both affect the middle derivative.
  x <- c(2, 3, 5)
  expect_equal(p$fg(x), list(fn = 1701, gr = c(802, 4600, -800)))
  expect_equal(p$he(x)[2, ], c(-800, 9000, -1200))
  # All links vanish, leaving just the first penalty.
  expect_equal(raw$fn(c(2, 4, 16, 256)), 1)

  # At the minimum, doubling each step leaves every link unchanged to first order.
  expect_equal(raw$hvp(rep(1, 4), c(1, 2, 4, 8)), c(2, 0, 0, 0))
})

test_that("CUTEst minimum values and locations have independent scopes", {
  for (name in names(cutest_min_n)) {
    p <- funconstrain_problem(name)
    ref <- p$reference
    small <- funconstrain_problem(name, n = cutest_min_n[[name]])
    other <- small$reference
    if (name == "bdqrtic") {
      for (record in c(ref, other)) {
        expect_identical(record$status, "unavailable")
        expect_null(record$value)
        expect_identical(record$reason, "no_stored_reference")
      }
      next
    }
    expect_identical(ref$xmin$status, "applicable")
    expect_identical(ref$fmin$status, "applicable")
    expect_equal(p$fn(ref$xmin$value), ref$fmin$value, tolerance = 1e-13)
    expect_lt(max(abs(p$gr(ref$xmin$value))), 1e-11)
    expect_identical(other$xmin$status, "not_applicable")
    expect_identical(other$xmin$source_configuration, list(n = 100L))
    expect_identical(other$xmin$value, ref$xmin$value)
    if (startsWith(name, "curly")) {
      expect_identical(other$fmin$status, "not_applicable")
      expect_identical(other$fmin$source_configuration, list(n = 100L))
      expect_lt(abs(ref$fmin$value / 100 + 100.31629024133106), 1e-12)
    } else {
      expect_identical(other$fmin$status, "applicable")
      expect_identical(other$fmin$value, 0)
      optimum <- if (name == "arwhead") c(1, 0) else c(1, 1)
      expect_identical(small$fn(optimum), 0)
    }
  }
})
