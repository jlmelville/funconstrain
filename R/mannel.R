#' Mannel's Piecewise Quadratic Problem
#'
#' The gradient is continuous, but the curvature changes by a factor of
#' 100 when a coordinate crosses zero. Every third coordinate is zero at
#' the solution. Choose `start = "sine"` to move these coordinates away from
#' zero at the start.
#'
#' @details
#' Let \eqn{b} repeat the triple \eqn{(1,-1,0)} and write
#' \eqn{x_+ = \max(0,x)} componentwise. The objective and gradient are
#' \deqn{f(x) = \tfrac{1}{2}\lVert x-b\rVert_2^2 +
#' \tfrac{99}{2}\lVert x_+\rVert_2^2,}
#' \deqn{\nabla f(x) = x-b+99x_+.}
#' The Hessian is diagonal with entries 1 for negative coordinates and
#' 100 for positive ones. The second derivative is undefined at zero.
#' As in [tointgor()], `he` and `hvp` use the right-hand value there,
#' which is 100 for this problem.
#'
#' @param n Number of variables. Must be a positive multiple of three.
#' @param start The paper's starting point `"paper"` uses `b`.
#'   The alternative `"sine"` uses `sin(seq_len(n))`.
#'
#' @return A list with starting vector `x0`, unique minimizer `xmin` repeating
#'   `c(0.01, -1, 0)` and minimum `fmin = 0.495 * (n / 3)`. Supply a finite
#'   vector of length `n` to `fn` (objective), `gr` (gradient), `fg` (a list
#'   with both `fn` and `gr`) and `he` (dense Hessian). `hvp(par, v)` multiplies
#'   the diagonal by a direction `v` of length `n` in linear time.
#'
#'   `quality(par)` returns `objective_gap`, the excess over the minimum
#'   computed without subtracting nearly equal objective values, and
#'   `zero_block_error`, the largest absolute value among the coordinates
#'   whose solution is zero.
#'
#'   `configuration` records `n` and `start`. `data$b` holds the vector `b`.
#'
#' @references
#' Florian Mannel (2025). A Globalization of L-BFGS and the Barzilai–Borwein
#' Method for Nonconvex Unconstrained Optimization. *Journal of Optimization
#' Theory and Applications*, 204, 47, Section 5.2.
#' <https://doi.org/10.1007/s10957-024-02565-5>
#'
#' @examples
#' p <- mannel()
#' p$fn(p$x0)
#' varied <- mannel(n = 6, start = "sine")
#' varied$quality(varied$x0)
#' varied$hvp(varied$x0, rep(1, 6))
#'
#' @export
mannel <- function(n = 300, start = c("paper", "sine")) {
  problem <- "Mannel"
  n <- validate_family_whole(n, problem, "n", min = 3L, multiple = 3L)
  start <- match.arg(start)
  b <- rep(c(1, -1, 0), length.out = n)
  x0 <- if (start == "paper") b else sin(seq_len(n))
  xmin <- rep(c(0.01, -1, 0), length.out = n)
  fmin <- 0.495 * (n / 3)
  target <- pmax(xmin, 0)

  # Complete the square about xmin. When a positive target is crossed,
  # the remaining linear term is -99 * target * par.
  gap <- function(par, positive) {
    penalty <- (positive - target)^2 - 2 * target * pmin(par, 0)
    0.5 * sum((par - xmin)^2 + 99 * penalty)
  }
  gradient <- function(par, positive) par - b + 99 * positive
  curvature <- function(par) 1 + 99 * (par >= 0)

  list(
    fn = function(par) {
      par <- validate_family_parameter(par, n, problem)
      fmin + gap(par, pmax(par, 0))
    },
    gr = function(par) {
      par <- validate_family_parameter(par, n, problem)
      gradient(par, pmax(par, 0))
    },
    he = function(par) {
      par <- validate_family_parameter(par, n, problem)
      validate_family_product(n, n, problem, "dense Hessian")
      diag(curvature(par))
    },
    fg = function(par) {
      par <- validate_family_parameter(par, n, problem)
      positive <- pmax(par, 0)
      list(fn = fmin + gap(par, positive), gr = gradient(par, positive))
    },
    x0 = x0,
    fmin = fmin,
    xmin = xmin,
    hvp = function(par, v) {
      par <- validate_family_parameter(par, n, problem)
      curvature(par) * product_direction(par, v)
    },
    quality = function(par) {
      par <- validate_family_parameter(par, n, problem)
      list(
        objective_gap = gap(par, pmax(par, 0)),
        zero_block_error = max(abs(par[b == 0]))
      )
    },
    configuration = list(n = n, start = start),
    data = list(b = b)
  )
}
