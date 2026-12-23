gfd <- function(par, fn, rel_eps = .Machine$double.eps^(1 / 3)) {
  g <- rep(0, length(par))
  for (i in seq_along(par)) {
    oldx <- par[i]
    h <- rel_eps * max(1, abs(oldx))
    par[i] <- oldx + h
    fplus <- fn(par)

    par[i] <- oldx - h
    fminus <- fn(par)
    par[i] <- oldx

    g[i] <- (fplus - fminus) / (2 * h)
  }
  g
}

expect_gfd <- function(testfun, par, tolerance = 1e-6) {
  expect_equal(gfd(par, testfun$fn), testfun$gr(par), tolerance = tolerance)
}

all_problem_catalog <- function() {
  rbind(funconstrain_catalog(), funconstrain_catalog("cutest"))
}

problem_factory_names <- function() {
  all_problem_catalog()$name
}

manufactured_factory_names <- function() {
  c("nonlinear_springs", "psd_factorization", "mannel", "spd_quadratic")
}

capture_error_message <- function(expr) {
  tryCatch(
    {
      force(expr)
      NA_character_
    },
    error = conditionMessage
  )
}

expect_all_checks <- function(checks) {
  results <- unlist(checks, recursive = TRUE, use.names = TRUE)
  stopifnot(
    is.logical(results),
    !is.null(names(results)),
    all(nzchar(names(results)))
  )

  failed <- names(results)[is.na(results) | !results]
  expect_identical(failed, character())
}

problem_factory_core_fields <- function() {
  c("fn", "gr", "he", "fg", "x0", "fmin", "xmin", "hvp")
}

get_problem_factory <- function(name) {
  getExportedValue("funconstrain", name)
}

standard_x0 <- function(testfun) {
  if (is.function(testfun$x0)) {
    return(testfun$x0())
  }
  testfun$x0
}

hessian_fd <- function(par, gr, rel_eps = .Machine$double.eps^(1 / 4)) {
  hessian <- matrix(0, nrow = length(par), ncol = length(par))

  for (i in seq_along(par)) {
    oldx <- par[i]
    h <- rel_eps * max(1, abs(oldx))

    par[i] <- oldx + h
    gplus <- gr(par)

    par[i] <- oldx - h
    gminus <- gr(par)
    par[i] <- oldx

    hessian[, i] <- (gplus - gminus) / (2 * h)
  }

  hessian
}

expect_hfd <- function(
  testfun,
  par,
  tolerance = 1e-6,
  rel_eps = .Machine$double.eps^(1 / 4)
) {
  analytic <- testfun$he(par)
  n <- length(par)
  expect_equal(
    list(
      value = analytic,
      is_matrix = is.matrix(analytic),
      is_numeric = is.numeric(analytic),
      dimensions = dim(analytic),
      is_symmetric = is.matrix(analytic) && isSymmetric(analytic)
    ),
    list(
      value = hessian_fd(par, testfun$gr, rel_eps),
      is_matrix = TRUE,
      is_numeric = TRUE,
      dimensions = c(n, n),
      is_symmetric = TRUE
    ),
    tolerance = tolerance
  )
}
