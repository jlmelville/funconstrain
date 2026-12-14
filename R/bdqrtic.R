#' BDQRTIC banded quartic
#'
#' Each window of four adjacent parameters also depends on the last
#' parameter. For \eqn{i = 1, \ldots, n-4}, the two residuals are
#' \eqn{3 - 4x_i} and
#' \deqn{x_i^2 + 2x_{i+1}^2 + 3x_{i+2}^2 + 4x_{i+3}^2 + 5x_n^2.}
#' The objective sums their squares over all windows.
#'
#' Use `n >= 5` (default 100), with `m = 2 * (n - 4)` residuals.
#' The starting point is all ones.
#'
#' @section Minima:
#' The sum of squares is strictly positive. For example, the first linear
#' residual vanishes at \eqn{x_1 = 3/4}, but the first quadratic residual
#' can only vanish if \eqn{x_1 = 0}.
#'
#' No reference minimum is stored. The factory returns `NA_real_` for
#' `fmin` and a vector of 100 missing values for `xmin`.
#' [funconstrain_problem()] reports both as `"unavailable"`.
#'
#' @return A list with objective `fn`, gradient `gr`, combined value and
#'   gradient `fg`, dense Hessian `he`, direct Hessian-vector product
#'   `hvp(par, v)`, starting point function `x0(n)` and missing references
#'   `fmin` and `xmin`. See [funconstrain] for callback details.
#' @references
#' The [CUTEst definition of BDQRTIC](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/BDQRTIC.SIF)
#' cites A. R. Conn, N. I. M. Gould, M. Lescrenier and Ph. L. Toint (1988),
#' *Performance of a multifrontal scheme for partially separable optimization*,
#' Report 88/4, FUNDP, Namur, problem 61. See also
#' [Andrei's problem 39](https://camo.ici.ro/neculai/TEST-FUNC.pdf#page=7).
#' @examples
#' p <- bdqrtic()
#' p$fg(p$x0(5))
#' p$hvp(p$x0(6), 1:6)
#' @export
bdqrtic <- function() {
  # A applies the five weights to each window. The quadratic residuals
  # are A(x^2), where the square is elementwise.
  weighted_sum <- function(z) {
    n <- length(z)
    i <- seq_len(n - 4L)
    z[i] + 2 * z[i + 1L] + 3 * z[i + 2L] + 4 * z[i + 3L] + 5 * z[n]
  }

  # Apply the transpose by accumulating each window's contributions.
  distribute <- function(z) {
    n <- length(z) + 4L
    out <- numeric(n)
    for (j in 0:3) {
      i <- seq_along(z) + j
      out[i] <- out[i] + (j + 1) * z
    }
    out[n] <- 5 * sum(z)
    out
  }

  residuals <- function(par) {
    n <- validate_dimension(length(par), "BDQRTIC", min = 5L)
    x <- promote_integer(par)
    list(
      x = x,
      linear = 3 - 4 * x[seq_len(n - 4L)],
      quadratic = weighted_sum(x^2)
    )
  }

  value <- function(r) sum(r$linear^2) + sum(r$quadratic^2)

  gradient <- function(r) {
    g <- 4 * r$x * distribute(r$quadratic)
    i <- seq_along(r$linear)
    g[i] <- g[i] - 8 * r$linear
    g
  }

  # The remaining Hessian term is 8 diag(x) A' A diag(x).
  diagonal <- function(r) {
    d <- 4 * distribute(r$quadratic)
    i <- seq_along(r$linear)
    d[i] <- d[i] + 32
    d
  }

  list(
    fn = function(par) value(residuals(par)),
    gr = function(par) gradient(residuals(par)),
    he = function(par) {
      r <- residuals(par)
      h <- diag(diagonal(r))
      for (i in seq_along(r$linear)) {
        j <- c(i + 0:3, length(par))
        h[j, j] <- h[j, j] + 8 * tcrossprod((1:5) * r$x[j])
      }
      h
    },
    fg = function(par) {
      r <- residuals(par)
      list(fn = value(r), gr = gradient(r))
    },
    x0 = function(n = 100L) {
      rep(1, validate_dimension(n, "BDQRTIC", min = 5L))
    },
    fmin = NA_real_,
    xmin = rep(NA_real_, 100L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      r <- residuals(par)
      diagonal(r) * v + 8 * r$x * distribute(weighted_sum(r$x * v))
    }
  )
}
