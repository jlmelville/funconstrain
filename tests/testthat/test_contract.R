test_that("problem factories expose documented core fields", {
  core_fields <- problem_factory_core_fields()
  factory_names <- c(problem_factory_names(), manufactured_factory_names())
  actual <- lapply(factory_names, function(name) {
    testfun <- get_problem_factory(name)()
    x0 <- standard_x0(testfun)

    list(
      has_core_fields = all(core_fields %in% names(testfun)),
      fn_is_function = is.function(testfun$fn),
      gr_is_function = is.function(testfun$gr),
      he_is_function = is.function(testfun$he),
      hvp_is_function = is.function(testfun$hvp),
      fg_is_function = is.function(testfun$fg),
      fmin_is_numeric = is.numeric(testfun$fmin),
      fmin_is_scalar = length(testfun$fmin) == 1L,
      xmin_is_nonempty = length(testfun$xmin) > 0L,
      x0_is_numeric = is.numeric(x0),
      x0_is_nonempty = length(x0) > 0L
    )
  })
  names(actual) <- factory_names

  expect_all_checks(actual)
})

test_that("gradient labels follow parameter order when present", {
  checks <- list()
  for (name in c(problem_factory_names(), manufactured_factory_names())) {
    problem <- get_problem_factory(name)()
    x <- standard_x0(problem)
    expected <- unname(problem$gr(x))
    names(x) <- paste0("p", seq_along(x))
    gr <- problem$gr(x)
    combined <- problem$fg(x)$gr
    checks[[name]] <- c(
      gr_values = identical(unname(gr), expected),
      gr_names = is.null(names(gr)) || identical(names(gr), names(x)),
      fg_values = identical(unname(combined), expected),
      fg_names = is.null(names(combined)) ||
        identical(names(combined), names(x))
    )
  }
  expect_all_checks(checks)
})

test_that("fixed-dimensional callbacks reject wrong-length parameters", {
  cases <- list(
    list(name = "rosen", n = 2L, problem = "Rosenbrock"),
    list(name = "freud_roth", n = 2L, problem = "Freudenstein-Roth"),
    list(name = "powell_bs", n = 2L, problem = "Powell Badly Scaled"),
    list(name = "brown_bs", n = 2L, problem = "Brown Badly Scaled"),
    list(name = "beale", n = 2L, problem = "Beale"),
    list(name = "jenn_samp", n = 2L, problem = "Jennrich-Sampson"),
    list(name = "helical", n = 3L, problem = "Helical Valley"),
    list(name = "bard", n = 3L, problem = "Bard"),
    list(name = "gauss", n = 3L, problem = "Gaussian"),
    list(name = "meyer", n = 3L, problem = "Meyer"),
    list(name = "gulf", n = 3L, problem = "Gulf"),
    list(name = "box_3d", n = 3L, problem = "Box 3D"),
    list(name = "powell_s", n = 4L, problem = "Powell Singular"),
    list(name = "wood", n = 4L, problem = "Wood"),
    list(name = "kow_osb", n = 4L, problem = "Kowalik-Osborne"),
    list(name = "brown_den", n = 4L, problem = "Brown Dennis"),
    list(name = "osborne_1", n = 5L, problem = "Osborne 1"),
    list(name = "biggs_exp6", n = 6L, problem = "Biggs EXP6"),
    list(name = "osborne_2", n = 11L, problem = "Osborne 2"),
    list(name = "himmelbb", n = 2L, problem = "HIMMELBB"),
    list(name = "tointgor", n = 50L, problem = "TOINTGOR")
  )

  actual <- character()
  expected <- character()
  for (case in cases) {
    testfun <- get_problem_factory(case$name)()
    for (callback in c("fn", "gr", "he", "fg")) {
      for (bad_n in c(case$n - 1L, case$n + 1L)) {
        key <- paste(case$name, callback, "n =", bad_n)
        actual[[key]] <- capture_error_message(
          testfun[[callback]](rep(0, bad_n))
        )
        expected[[key]] <- paste0(
          case$problem,
          ": n is outside the allowed range"
        )
      }
    }
  }

  expect_identical(actual, expected)
})

test_that("reported xmin values evaluate to reported fmin values", {
  factory_names <- c(problem_factory_names(), manufactured_factory_names())
  factories <- setNames(
    lapply(factory_names, function(name) {
      get_problem_factory(name)()
    }),
    factory_names
  )
  expect_true(anyNA(factories$box_3d$xmin))
  factories$box_3d <- NULL
  expect_identical(factories$tointgor$fmin, 1373.90546067)
  expect_identical(factories$tointgor$xmin, rep(NA_real_, 50L))
  factories$tointgor <- NULL
  for (name in c("bdqrtic", "sinquad", "broydn7d")) {
    expect_identical(factories[[name]]$fmin, NA_real_)
    expect_identical(factories[[name]]$xmin, rep(NA_real_, 100L))
    factories[[name]] <- NULL
  }
  factories[["gulf m=10"]] <- gulf(m = 10)

  checks <- lapply(factories, function(testfun) {
    if (anyNA(testfun$xmin)) {
      return(c(xmin_is_available = FALSE))
    }
    objective <- testfun$fn(testfun$xmin)
    tolerance <- max(1e-8, abs(testfun$fmin) * 1e-5)
    c(
      objective_is_finite = is.finite(objective),
      objective_matches_fmin = abs(objective - testfun$fmin) <= tolerance
    )
  })

  expect_all_checks(checks)
})

test_that("stored rank-one solutions satisfy the weighted sum constraints", {
  plain <- linfun_r1()
  zeros <- linfun_r1z()
  expect_equal(sum((1:5) * plain$xmin), 3 / 201, tolerance = 1e-14)
  expect_equal(sum((2:4) * zeros$xmin[2:4]), 3 / 197, tolerance = 1e-14)
  for (problem in list(plain, zeros)) {
    expect_lt(max(abs(problem$gr(problem$xmin))), 1e-8)
    expect_equal(problem$fn(problem$xmin), problem$fmin, tolerance = 1e-13)
  }
})

test_that("rank-one callbacks retain small terms when large products cancel", {
  # Both weighted sums are 1/4. The second also needs the low bits of 3*x[3].
  a <- 2^50
  points <- list(
    c(0, 1 / 8, a, -3 * a / 4, 0),
    c(0, -1 / 4, a + 1 / 4, -3 * a / 4, 0)
  )
  # Both problems have five varying residuals and sum(i^2) = 55.
  residuals <- (1:5) / 4 - 1
  for (x in points) {
    for (p in list(linfun_r1(5), linfun_r1z(7))) {
      j <- if (p$m == 5) 1:5 else c(0, 2, 3, 4, 0)
      expect_equal(p$fn(x), sum(residuals^2) + (p$m - 5))
      expect_equal(p$gr(x), 2 * sum(1:5 * residuals) * j)
      expect_identical(p$fg(x), list(fn = p$fn(x), gr = p$gr(x)))
      expect_equal(p$hvp(x, x), 2 * 55 / 4 * j)
    }
  }
})

test_that("linfun_r1z handles empty interiors at n=1 and n=2", {
  m_values <- c(1, 100)
  actual <- lapply(1:2, function(n) {
    testfun <- linfun_r1z(m_values[[n]])
    x <- seq_len(n)
    combined <- testfun$fg(x)

    list(
      fn = testfun$fn(x),
      gr = testfun$gr(x),
      fg_fn = combined$fn,
      fg_gr = combined$gr,
      he = testfun$he(x)
    )
  })
  names(actual) <- paste0("n=", 1:2)
  expected <- lapply(1:2, function(n) {
    m <- m_values[[n]]
    list(
      fn = m,
      gr = rep(0, n),
      fg_fn = m,
      fg_gr = rep(0, n),
      he = matrix(0, nrow = n, ncol = n)
    )
  })
  names(expected) <- names(actual)

  expect_equal(actual, expected)
})
