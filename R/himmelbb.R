#' HIMMELBB two-variable function
#'
#' The CUTEst problem HIMMELBB has one residual and two parameters,
#' with starting point \eqn{(-1.2, 1)}. The objective is
#' \deqn{\left[xy(1-x)(1-y-x(1-x)^5)\right]^2.}
#'
#' @section Derivatives:
#' Write the residual as \eqn{a r}, where \eqn{a = xy(1-x)} and
#' \eqn{r = 1-y-x(1-x)^5}. The second derivative of the residual
#' with respect to \eqn{x} contains \eqn{2 a_x r_x}. The linked SIF
#' definition omits one contribution of \eqn{y(1-x)r_x}. Both
#' `he()` and `hvp()` include the full product rule here.
#'
#' @section Minima:
#' The stored point \eqn{(0, 0)} has `fmin = 0`. Every point on either
#' axis, the line \eqn{x = 1} or the curve \eqn{y = 1-x(1-x)^5} also
#' gives zero. At the origin both the gradient and the Hessian vanish.
#'
#' @template factory-return
#' @references
#' D. M. Himmelblau (1972), *Applied Nonlinear Programming*, problem 27.
#' See the [CUTEst HIMMELBB definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HIMMELBB.SIF).
#' @examples
#' p <- himmelbb()
#' p$fg(p$x0)
#' p$hvp(c(0.5, 0.5), c(1, 0))
#' @export
himmelbb <- function() {
  terms_at <- function(par) {
    validate_dimension(length(par), "HIMMELBB", min = 2L, max = 2L)
    par <- unname(promote_integer(par))
    x <- par[1L]
    y <- par[2L]
    t <- 1 - x
    a <- x * y * t
    r <- 1 - y - x * t^5
    list(
      x = x,
      y = y,
      t = t,
      a = a,
      r = r,
      u = a * r,
      ax = y * (1 - 2 * x),
      ay = x * t,
      rx = (6 * x - 1) * t^4
    )
  }

  residual_gradient <- function(z) {
    c(z$ax * z$r + z$a * z$rx, z$ay * z$r - z$a)
  }

  gradient <- function(z) 2 * z$u * residual_gradient(z)

  fixed_problem(
    fn = function(par) terms_at(par)$u^2,
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      z <- terms_at(par)
      rxx <- 10 * z$t^3 * (1 - 3 * z$x)
      xx <- -2 * z$y * z$r + 2 * z$ax * z$rx + z$a * rxx
      xy <- (1 - 2 * z$x) * z$r - z$ax + z$ay * z$rx
      hu <- matrix(c(xx, xy, xy, -2 * z$ay), 2L)
      2 * (tcrossprod(residual_gradient(z)) + z$u * hu)
    },
    fg = function(par) {
      z <- terms_at(par)
      list(fn = z$u^2, gr = gradient(z))
    },
    x0 = c(-1.2, 1),
    fmin = 0,
    xmin = c(0, 0)
  )
}
