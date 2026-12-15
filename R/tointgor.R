#' Toint's operations research problem
#'
#' TOINTGOR has 50 variables, all starting at zero. The columns of the
#' incidence matrix \eqn{A} describe how each variable enters the 33
#' balances \eqn{t = Ax - d}. The objective is
#' \deqn{\sum_{i=1}^{50}\alpha_i |x_i|\log(1+|x_i|) +
#'       \sum_{j=1}^{33}\beta_j b(t_j).}
#' For negative \eqn{t}, \eqn{b(t)=t^2}. For nonnegative \eqn{t},
#' \eqn{b(t)=t^2\log(1+t)}. The first derivative is continuous at zero,
#' but the second derivative jumps from two to zero. At zero, `he()`
#' and `hvp()` use the right-hand value as in CUTEst.
#'
#' @section Minima:
#' The SIF file reports `fmin = 1373.90546067`. It gives no corresponding
#' location. The factory returns 50 missing values for `xmin`.
#'
#' @template factory-return
#' @references
#' Ph. L. Toint (1978), *Some numerical results using a sparse matrix
#' updating formula in unconstrained optimization*, Mathematics of
#' Computation 32, 839-852.
#' The fixed data come from the [CUTEst TOINTGOR definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/TOINTGOR.SIF).
#' See `system.file("COPYRIGHTS", package = "funconstrain")` for the notice.
#' @examples
#' p <- tointgor()
#' p$fn(p$x0)
#' p$hvp(p$x0, rep(1, 50))
#' @export
tointgor <- function() {
  # Fixed data adapted from TOINTGOR.SIF. See inst/COPYRIGHTS.
  # fmt: skip
  alpha <- c(
    1.25, 1.40, 2.40, 1.40, 1.75, 1.20, 2.25, 1.20, 1.00, 1.10,
    1.50, 1.60, 1.25, 1.25, 1.20, 1.20, 1.40, 0.50, 0.50, 1.25,
    1.80, 0.75, 1.25, 1.40, 1.60, 2.00, 1.00, 1.60, 1.25, 2.75,
    1.25, 1.25, 1.25, 3.00, 1.50, 2.00, 1.25, 1.40, 1.80, 1.50,
    2.20, 1.40, 1.50, 1.25, 2.00, 1.50, 1.25, 1.40, 0.60, 1.50
  )
  # fmt: skip
  beta <- c(
    1, 1.5, 1, 0.1, 1.5, 2, 1, 1.5, 3, 2, 1,
    3, 0.1, 1.5, 0.15, 2, 1, 0.1, 3, 0.1, 1.2, 1,
    0.1, 2, 1.2, 3, 1.5, 3, 2, 1, 1.2, 2, 1
  )
  # fmt: skip
  d <- c(
    -5, -5, -5, -2.5, -6, -6, -5, -6, -10, -6, -5,
    -9, -2, -7, -2.5, -6, -5, -2, -9, -2, -5, -5,
    -2.5, -5, -6, -10, -7, -10, -6, -5, -4, -4, -4
  )
  # Each row lists variable indices with their signs in the balance.
  rows <- list(
    c(-31, 1),
    c(-1, 2, 3),
    c(-2, 4, 5),
    c(-4, 6, 7),
    c(-6, 8, 9),
    c(-8, 10, 11),
    c(-10, 12, 13),
    c(-12, 14, 15),
    c(-11, -13, -14, 16, 17),
    c(-16, 18, 19),
    c(-9, -18, 20),
    c(-5, -20, -21),
    c(-19, 22, 23, 24),
    c(-23, 25, 26),
    c(-7, -25, 27, 28),
    c(-28, 29, 30),
    c(-29, 31, 32),
    c(-32, 33, 34),
    c(-3, -33, 35),
    c(-35, 21, 36),
    c(-36, 37, 38),
    c(-30, -37, 39),
    c(-38, -39, 40),
    c(-40, 41, 42),
    c(-41, 43, 44, 50),
    c(-44, 45, 46, 47),
    c(-46, 48),
    c(-42, -45, -48, -50, 49),
    c(-26, -34, -43),
    c(-15, -17, -24, -47),
    -49,
    -22,
    -27
  )
  a <- matrix(0, 33L, 50L)
  for (i in seq_along(rows)) {
    j <- rows[[i]]
    a[i, abs(j)] <- sign(j)
  }

  terms_at <- function(par) {
    validate_dimension(length(par), "TOINTGOR", min = 50L, max = 50L)
    x <- unname(promote_integer(par))
    t <- as.vector(a %*% x) - d
    list(x = x, t = t, lx = log1p(abs(x)), lt = log1p(abs(t)))
  }

  value <- function(z) {
    sum(alpha * abs(z$x) * z$lx) +
      sum(beta * z$t^2 * ifelse(z$t < 0, 1, z$lt))
  }

  gradient <- function(z) {
    u <- abs(z$x)
    t <- z$t
    dx <- sign(z$x) * (z$lx + u / (1 + u))
    dt <- t * ifelse(t < 0, 2, 2 * z$lt + t / (1 + abs(t)))
    alpha * dx + as.vector(crossprod(a, beta * dt))
  }

  fixed_problem(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      z <- terms_at(par)
      u <- abs(z$x)
      q <- z$t / (1 + abs(z$t))
      dxx <- (2 + u) / (1 + u)^2
      dtt <- ifelse(z$t < 0, 2, q * (4 - q) + 2 * z$lt)
      diag(alpha * dxx) + crossprod(a, (beta * dtt) * a)
    },
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = numeric(50L),
    fmin = 1373.90546067,
    xmin = rep(NA_real_, 50L)
  )
}
