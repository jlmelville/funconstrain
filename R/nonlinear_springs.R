#' Manufactured Nonlinear Springs Problem
#'
#' Find the equilibrium of a spring network with a known solution on a square
#' grid. The `quality()` callback checks both the values at grid points and
#' the slopes along edges. Either can be accurate while the other is still
#' far from the solution. Set `gamma = 0` for a quadratic problem or increase
#' it to make the springs nonlinear without moving the solution.
#'
#' @details
#' The network has an interior `grid_size` by `grid_size` grid on the unit
#' square, with zero boundary values. The grid spacing is
#' `h = 1 / (grid_size + 1)`. Let `D` take oriented differences along edges and
#' divide by `h`. Write `z = D x` for the current edge values and `s = D x_*`
#' for those at the known solution. The objective is
#' \deqn{h^2 \sum_e (z_e-s_e)^2\left\{\frac{1}{2}+
#' \frac{\gamma}{4}\left[(z_e+s_e)^2+2s_e^2\right]\right\}.}
#' Thus the generated target `x_*` is a known global minimizer, and `gamma = 0`
#' gives the harmonic member of the family.
#'
#' Before normalization, the smooth target at interior point `(i, j)` is
#' \deqn{\sin(\pi i h)\sin(\pi j h) +
#' 0.1\sin(3\pi i h)\sin(2\pi j h).}
#' Scale this field so that `max(abs(D x_*))` is one. For the rough target,
#' multiply the smooth field by \eqn{(-1)^{i+j}} and scale it again to the
#' same maximum absolute slope. Both fields have zero boundary values.
#'
#' The start is a seeded Gaussian mixture of the discrete sine basis.
#' Its coefficient for mode `(p, q)` is
#' divided by \eqn{(p^2+q^2)^{1/2}}, then the resulting field is also scaled so
#' that its maximum absolute edge slope is one.
#'
#' @param grid_size Number of interior points along each grid direction. Must
#'   be a whole number of at least three.
#' @param gamma Nonlinearity strength. Must be finite and nonnegative.
#' @param seed Whole-number random seed in `[0, .Machine$integer.max]`.
#' @param target Either `"smooth"` (default) or `"rough"`. For a fixed grid
#'   and seed, changing `target` or `gamma` leaves the starting point unchanged.
#'
#' @return A list with a numeric starting point `x0`, the minimizing field
#'   `xmin` and `fmin = 0`. Both vectors hold the `n = grid_size^2` interior
#'   values in column-major order. Supply finite parameter vectors in this
#'   order to `fn` (objective), `gr` (gradient), `fg` (a list with both `fn`
#'   and `gr`) and `he` (dense Hessian).
#'
#'   `hvp(par, v)` multiplies the Hessian by a direction of length `n` in
#'   the same order. It computes
#'   \deqn{h^2 D^T [(1 + 3\gamma (D x)^2) \odot D v]}
#'   using elementwise powers and products on edges. This takes linear
#'   storage in `n`. At a common point the two targets have the same Hessian.
#'
#'   `quality(par)` returns two relative errors.
#'
#'   - `relative_field_error` is
#'     \eqn{\lVert x-x_*\rVert_2/\lVert x_*\rVert_2}.
#'   - `relative_edge_error` is
#'     \eqn{\lVert D(x-x_*)\rVert_2/\lVert D x_*\rVert_2}.
#'
#'   `configuration` records the constructor arguments and `n`. `data` holds
#'   the grid spacing `h` and oriented `edge_from` and `edge_to` indices.
#'   Index zero denotes a fixed boundary value.
#'
#' @template manufactured-rng
#' @examples
#' problem <- nonlinear_springs(grid_size = 4, gamma = 10)
#' problem$fn(problem$x0)
#' problem$quality(problem$xmin)
#' rough <- nonlinear_springs(grid_size = 4, target = "rough")
#' rough$hvp(rough$x0, rough$xmin)
#'
#' @export
nonlinear_springs <- function(
  grid_size = 8,
  gamma = 10,
  seed = 101,
  target = c("smooth", "rough")
) {
  target <- match.arg(target)
  problem <- "Nonlinear Springs"
  grid_size <- validate_family_whole(
    grid_size,
    problem,
    "grid_size",
    min = 3L
  )
  gamma <- validate_family_scalar(gamma, problem, "gamma", min = 0)
  seed <- validate_family_whole(seed, problem, "seed", min = 0L)
  n <- validate_family_product(
    grid_size,
    grid_size,
    problem,
    "parameter dimension"
  )
  validate_family_product(
    2L * grid_size,
    grid_size + 1L,
    problem,
    "edge dimension"
  )
  validate_family_product(n, 4L, problem, "incident dimension")
  h <- 1 / (grid_size + 1)

  # List edges down columns first, then across rows. Each line starts
  # and ends at a fixed boundary node, represented by index zero.
  grid <- seq_len(grid_size)
  nodes <- matrix(seq_len(n), grid_size)
  edge_from <- c(rbind(0L, nodes), rbind(0L, t(nodes)))
  edge_to <- c(rbind(nodes, 0L), rbind(t(nodes), 0L))
  apply_d <- function(par) {
    values <- c(0, par)
    (values[edge_to + 1L] - values[edge_from + 1L]) / h
  }

  # The outgoing edge follows the incoming one in each direction.
  down <- nodes + col(nodes) - 1L
  across <- t(down) + n + grid_size
  apply_dt <- function(edges) {
    rowSums(cbind(
      edges[down],
      -edges[down + 1L],
      edges[across],
      -edges[across + 1L]
    )) /
      h
  }

  sine_basis <- outer(grid, grid, function(i, mode) sin(pi * i * mode * h))
  target_field <- outer(
    grid,
    grid,
    function(i, j) {
      sin(pi * i * h) *
        sin(pi * j * h) +
        0.1 * sin(3 * pi * i * h) * sin(2 * pi * j * h)
    }
  )
  target_field <- as.vector(target_field)
  target_scale <- 1 / max(abs(apply_d(target_field)))
  xmin <- target_scale * target_field
  if (target == "rough") {
    xmin <- xmin * as.vector((-1)^outer(grid, grid, `+`))
    xmin <- xmin / max(abs(apply_d(xmin)))
  }
  target_edges <- apply_d(xmin)

  gaussian_coefficients <- with_family_rng(
    seed,
    matrix(stats::rnorm(n), nrow = grid_size, ncol = grid_size)
  )
  filtered_coefficients <- gaussian_coefficients /
    sqrt(outer(grid^2, grid^2, `+`))
  start_field <- sine_basis %*% filtered_coefficients %*% t(sine_basis)
  start_field <- as.vector(start_field)
  start_scale <- 1 / max(abs(apply_d(start_field)))
  x0 <- start_scale * start_field

  slopes <- function(par) {
    apply_d(validate_family_parameter(par, n, problem))
  }
  value <- function(z) {
    energy <- 0.5 + gamma / 4 * ((z + target_edges)^2 + 2 * target_edges^2)
    h^2 * sum((z - target_edges)^2 * energy)
  }
  gradient <- function(z) {
    stiffness <- 1 + gamma * (z^2 + z * target_edges + target_edges^2)
    h^2 * apply_dt((z - target_edges) * stiffness)
  }
  fg <- function(par) {
    z <- slopes(par)
    list(fn = value(z), gr = gradient(z))
  }
  hvp <- function(par, v) {
    z <- slopes(par)
    dv <- apply_d(product_direction(par, v))
    h^2 * apply_dt((1 + 3 * gamma * z^2) * dv)
  }
  he <- function(par) {
    z <- slopes(par)
    validate_family_product(n, n, problem, "dense Hessian")
    weights <- 1 + 3 * gamma * z^2
    hessian <- matrix(0, nrow = n, ncol = n)
    for (current_edge in seq_along(edge_from)) {
      from <- edge_from[current_edge]
      to <- edge_to[current_edge]
      weight <- weights[current_edge]
      if (from > 0L) {
        hessian[from, from] <- hessian[from, from] + weight
      }
      if (to > 0L) {
        hessian[to, to] <- hessian[to, to] + weight
      }
      if (from > 0L && to > 0L) {
        hessian[from, to] <- hessian[from, to] - weight
        hessian[to, from] <- hessian[to, from] - weight
      }
    }
    hessian
  }
  target_field_norm <- sqrt(sum(xmin^2))
  target_edge_norm <- sqrt(sum(target_edges^2))
  quality <- function(par) {
    par <- validate_family_parameter(par, n, problem)
    error <- par - xmin
    list(
      relative_field_error = sqrt(sum(error^2)) / target_field_norm,
      relative_edge_error = sqrt(sum(apply_d(error)^2)) / target_edge_norm
    )
  }

  list(
    fn = function(par) value(slopes(par)),
    gr = function(par) gradient(slopes(par)),
    he = he,
    fg = fg,
    x0 = x0,
    fmin = 0,
    xmin = xmin,
    hvp = hvp,
    quality = quality,
    configuration = list(
      grid_size = grid_size,
      gamma = gamma,
      seed = seed,
      target = target,
      n = n
    ),
    data = list(
      h = h,
      edge_from = edge_from,
      edge_to = edge_to
    )
  )
}
