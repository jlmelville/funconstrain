expect_product <- function(problem, x, v, label) {
  actual <- problem$hvp(x, v)
  h <- problem$he(x)
  expected <- as.vector(h %*% v)
  expect_type(actual, "double")
  expect_null(dim(actual))
  expect_length(actual, length(x))
  # Cancellation in a row can hide the size of the summands.
  scale <- pmax(1, as.vector(abs(h) %*% abs(v)))
  expect_true(all(is.finite(actual)), info = label)
  expect_true(all(abs(actual - expected) <= 1e-10 * scale), info = label)
}

test_that("factories and resolved products agree across the catalog", {
  for (name in problem_factory_names()) {
    p <- funconstrain_problem(name)
    raw <- get_problem_factory(name)()
    x <- p$x0
    v <- cos(seq_along(x))
    expect_product(raw, x, v, name)
    # Break symmetries of the standard start and change the direction.
    y <- x + 0.001 * v
    u <- sin(seq_along(x))
    expect_product(p, y, u, name)
    expect_equal(raw$hvp(y, u), p$hvp(y, u), info = name)
  }
})

test_that("products respect small dimensions, zeros and configurable residual counts", {
  for (name in c(
    "penalty_1",
    "penalty_2",
    "var_dim",
    "trigon",
    "brown_al",
    "disc_bv",
    "disc_ie",
    "broyden_tri",
    "broyden_band",
    "linfun_fr",
    "linfun_r1",
    "linfun_r1z",
    "chebyquad"
  )) {
    p <- get_problem_factory(name)()
    expect_product(p, 0L, 2L, name)
  }
  for (name in c("linfun_fr", "linfun_r1", "linfun_r1z", "chebyquad")) {
    p <- funconstrain_problem(name, n = 4, m = 9)
    expect_product(p, p$x0, 1:4, name)
  }
  for (x in list(c(0, 2, 3), c(2, 0, 0), c(0, 0, 0))) {
    expect_product(brown_al(), x, 1:3, "brown_al")
  }
  expect_product(watson(), c(1, 2), c(1, 0), "watson")
})

test_that("a product requires one direction component per parameter", {
  for (p in list(
    rosen(),
    ex_rosen(),
    funconstrain_problem("ex_rosen", n = 2)
  )) {
    for (v in list(1, 1:3, matrix(1:2), c(TRUE, FALSE))) {
      expect_error(p$hvp(c(1, 2), v), "v must be a numeric vector")
    }
    expect_error(p$hvp(1:3, 1:3), "length|multiple|range")
  }
  p <- funconstrain_problem("ex_rosen", n = 2)
  expect_error(p$hvp(1:4, 1:4), "length 2")
})
