#' DIXON3DQ quadratic
#'
#' This CUTEst problem penalizes deviations of the first and last parameters
#' from one and differences between consecutive parameters starting at the
#' **second** parameter. The first parameter is independent of the rest.
#' \deqn{(x_1 - 1)^2 + (x_n - 1)^2 + \sum_{i=2}^{n-1}(x_i - x_{i+1})^2}
#'
#' Use `n >= 2` (default 100), with `m = n` residuals. For `n = 2` the sum
#' of differences is empty. The starting point is all negative ones.
#'
#' @section Minima:
#' The all-ones vector gives `fmin = 0` for every supported `n`.
#' The stored `xmin` has length 100.
#'
#' @template factory-return
#' @references
#' N. Andrei, [Test functions for unconstrained optimization](https://camo.ici.ro/neculai/TEST-FUNC.pdf),
#' problem 55. See also the [DIXON3DQ definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DIXON3DQ.SIF).
#' @examples
#' p <- dixon3dq()
#' p$fg(c(1, 2, 4, 8))
#' p$hvp(p$x0(4), 1:4)
#' @export
dixon3dq <- function() {
  residuals <- function(par, target = 1) {
    n <- validate_dimension(length(par), "DIXON3DQ", min = 2L)
    x <- promote_integer(par)
    i <- seq_len(n - 2L) + 1L
    c(x[1] - target, x[i] - x[i + 1L], x[n] - target)
  }

  gradient <- function(r) {
    i <- seq_len(length(r) - 2L) + 1L
    g <- 2 * unname(r)
    g[i + 1L] <- g[i + 1L] - 2 * r[i]
    g
  }

  list(
    fn = function(par) sum(residuals(par)^2),
    gr = function(par) gradient(residuals(par)),
    he = function(par) {
      n <- validate_dimension(length(par), "DIXON3DQ", min = 2L)
      h <- diag(c(2, 2, rep(4, n - 2L)))
      i <- seq_len(n - 2L) + 1L
      h[cbind(i, i + 1L)] <- -2
      h[cbind(i + 1L, i)] <- -2
      h
    },
    fg = function(par) {
      r <- residuals(par)
      list(fn = sum(r^2), gr = gradient(r))
    },
    x0 = function(n = 100L) {
      rep(-1, validate_dimension(n, "DIXON3DQ", min = 2L))
    },
    fmin = 0,
    xmin = rep(1, 100L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      # The Hessian is constant. Drop the affine shift from the gradient.
      gradient(residuals(v, target = 0))
    }
  )
}
