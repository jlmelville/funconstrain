test_that("manufactured callbacks agree at small and default dimensions", {
  for (p in list(
    nonlinear_springs(3, gamma = 0),
    nonlinear_springs(4, target = "rough"),
    nonlinear_springs(),
    psd_factorization(2, 2, kappa = 1),
    psd_factorization(3, 2),
    psd_factorization(),
    mannel(3),
    mannel(6, start = "sine"),
    mannel(),
    spd_quadratic(2, kappa = 1),
    spd_quadratic(3, angle = pi / 6),
    spd_quadratic()
  )) {
    n <- p$configuration$n
    x <- p$x0
    expect_length(x, n)
    expect_length(p$xmin, n)
    expect_identical(p$fg(x), list(fn = p$fn(x), gr = p$gr(x)))
    expect_length(p$gr(x), n)
    expect_identical(dim(p$he(x)), c(n, n))
    v <- cos(seq_along(x))
    expect_equal(p$hvp(x, v), as.vector(p$he(x) %*% v), tolerance = 1e-12)
    expect_identical(p$fn(p$xmin), p$fmin)
    expect_lt(max(abs(p$gr(p$xmin))), 1e-13)
    expect_equal(unlist(p$quality(p$xmin), use.names = FALSE), c(0, 0))
  }
})

test_that("manufactured derivatives agree with independent differences at several scales", {
  for (p in list(
    nonlinear_springs(3, gamma = 0),
    nonlinear_springs(3, seed = 3),
    nonlinear_springs(4, seed = 3, target = "rough"),
    psd_factorization(4, 2, seed = 3),
    mannel(6, start = "sine"),
    spd_quadratic(5, kappa = 10, angle = -pi / 5)
  )) {
    v <- cos(seq_along(p$x0))
    v <- v / sqrt(sum(v^2))
    for (scale in c(0.01, 1, 10)) {
      x <- scale * p$x0 + sin(seq_along(p$x0)) / 20
      slope <- sum(p$gr(x) * v)
      hv <- p$hvp(x, v)
      expect_equal(hv, c(p$he(x) %*% v), tolerance = 1e-12)
      for (step in 10^(-4:-6) * max(1, sqrt(sum(x^2)))) {
        plus <- p$fg(x + step * v)
        minus <- p$fg(x - step * v)
        df <- (plus$fn - minus$fn) / (2 * step)
        dg <- (plus$gr - minus$gr) / (2 * step)
        expect_lt(abs(df - slope), 2e-6 * max(1, abs(slope)))
        expect_lt(sqrt(sum((dg - hv)^2)), 2e-6 * max(1, sqrt(sum(hv^2))))
      }
    }
  }
})

test_that("manufactured products work beyond the dense Hessian size limit", {
  for (p in list(
    nonlinear_springs(216, target = "rough"),
    psd_factorization(12000, 4),
    mannel(48000, start = "sine"),
    spd_quadratic(48000, angle = pi / 6)
  )) {
    x <- p$x0
    v <- sin(seq_along(x))
    v <- v / sqrt(sum(v^2))
    step <- 1e-6
    dg <- (p$gr(x + step * v) - p$gr(x - step * v)) / (2 * step)
    hv <- p$hvp(x, v)
    expect_error(p$he(x), "dense Hessian")
    expect_length(hv, length(x))
    expect_true(all(is.finite(hv)))
    expect_lt(sqrt(sum((dg - hv)^2)), 1e-7 * sqrt(sum(hv^2)))
  }
})

test_that("seeded problems validate seeds", {
  for (factory in list(nonlinear_springs, psd_factorization)) {
    for (bad in list(-1, 1.5, matrix(1), 2^31)) {
      expect_error(factory(seed = bad), "seed")
    }
  }
})

test_that("manufactured problems validate parameters and directions", {
  for (name in manufactured_factory_names()) {
    p <- get_problem_factory(name)()
    n <- length(p$x0)
    integer_par <- seq_len(n)
    x <- as.numeric(integer_par)
    malformed <- list(
      numeric(n - 1),
      numeric(n + 1),
      rep(NA_real_, n),
      rep(Inf, n),
      rep(TRUE, n),
      rep(1 + 0i, n),
      matrix(x),
      rep("a", n)
    )
    for (callback in list(p$fn, p$gr, p$he, p$fg, p$quality)) {
      expect_equal(callback(integer_par), callback(x))
      for (par in malformed) {
        expect_error(callback(par), "finite real numeric vector of length")
      }
    }
    expect_equal(p$hvp(integer_par, integer_par), p$hvp(x, x))
    expect_error(p$hvp(x[-1], x[-1]), "par must be")
    for (v in list(1, matrix(x), rep(TRUE, n))) {
      expect_error(p$hvp(x, v), "v must be a numeric vector")
    }
  }
})

test_that("manufactured problems restore RNG settings and the Inversion stream", {
  old_kind <- RNGkind()
  old_seed <- globalenv()[[".Random.seed"]]
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      env <- globalenv()
      env[[".Random.seed"]] <- old_seed
    }
  })

  for (factory in list(nonlinear_springs, psd_factorization)) {
    for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
      set.seed(812, kind, "Inversion", "Rejection")
      expected <- c(stats::rnorm(3), stats::runif(3))
      set.seed(812)
      saved <- globalenv()[[".Random.seed"]]
      p <- factory(seed = 7)
      expect_identical(globalenv()[[".Random.seed"]], saved)
      expect_identical(c(stats::rnorm(3), stats::runif(3)), expected)
    }
    set.seed(811, "L'Ecuyer-CMRG", "Box-Muller", "Rejection")
    saved_kind <- RNGkind()
    saved <- globalenv()[[".Random.seed"]]
    q <- factory(seed = 7)
    expect_identical(RNGkind(), saved_kind)
    expect_identical(globalenv()[[".Random.seed"]], saved)
    expect_identical(p$x0, q$x0)
    expect_identical(p$xmin, q$xmin)

    rm(".Random.seed", envir = .GlobalEnv)
    factory(seed = 7)
    expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  }
})

test_that("manufactured problems retain callbacks across serialization", {
  for (p in list(
    nonlinear_springs(4, target = "rough"),
    psd_factorization(4, 2),
    mannel(6, start = "sine"),
    spd_quadratic(5, angle = pi / 7)
  )) {
    restored <- unserialize(serialize(p, NULL))
    x <- restored$x0
    expect_identical(x, p$x0)
    expect_identical(restored$xmin, p$xmin)
    expect_identical(restored$data, p$data)
    expect_identical(restored$fg(x), p$fg(x))
    expect_identical(restored$hvp(x, x), p$hvp(x, x))
    expect_identical(restored$quality(x), p$quality(x))
  }
})
