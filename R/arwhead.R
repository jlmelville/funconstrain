#' ARWHEAD quartic
#'
#' Each term couples one parameter to the last, giving the Hessian its
#' arrowhead shape. Set \eqn{a_i = x_i^2 + x_n^2}. The objective is
#' \deqn{\sum_{i=1}^{n-1} (a_i^2 - 4 x_i + 3).}
#' To preserve small positive values near the minimum, the callbacks evaluate
#' each term as \eqn{(a_i - 1)^2 + 2(x_i - 1)^2 + 2x_n^2}.
#'
#' Use `n >= 2` (default 100). The starting point is all ones. The catalogue
#' treats this as a scalar objective with no residual count.
#'
#' @section Minima:
#' The minimum is zero at ones followed by a zero for every supported `n`.
#' The stored `xmin` has length 100.
#'
#' @template factory-return
#' @references
#' The [CUTEst definition of ARWHEAD](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/ARWHEAD.SIF)
#' cites A. R. Conn, N. I. M. Gould, M. Lescrenier and Ph. L. Toint (1988),
#' *Performance of a multifrontal scheme for partially separable optimization*,
#' Report 88/4, FUNDP, Namur, problem 55. See also
#' [Andrei's problem 35](https://camo.ici.ro/neculai/TEST-FUNC.pdf#page=7).
#' @examples
#' p <- arwhead()
#' p$fg(p$x0(4))
#' p$he(c(1, 2, 3, 0))
#' @export
arwhead <- function() {
  terms_at <- function(par) {
    n <- validate_dimension(length(par), "ARWHEAD", min = 2L)
    x <- unname(promote_integer(par))
    u <- x[-n]
    y <- x[n]
    list(u = u, y = y, shift = (u - 1) * (u + 1) + y^2)
  }

  value <- function(z) {
    sum(z$shift^2 + 2 * (z$u - 1)^2 + 2 * z$y^2)
  }

  gradient <- function(z) {
    last <- 4 * z$y * (sum(z$u^2) + length(z$u) * z$y^2)
    c(4 * (z$u * z$shift + (z$u - 1)), last)
  }

  arrow <- function(par) {
    n <- validate_dimension(length(par), "ARWHEAD", min = 2L)
    x <- promote_integer(par)
    u <- x[-n]
    y <- x[n]
    list(
      diagonal = c(12 * u^2 + 4 * y^2, 4 * sum(u^2) + 12 * (n - 1) * y^2),
      cross = 8 * y * u
    )
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      a <- arrow(par)
      n <- length(par)
      h <- diag(a$diagonal)
      h[n, -n] <- h[-n, n] <- a$cross
      h
    },
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = function(n = 100L) {
      rep(1, validate_dimension(n, "ARWHEAD", min = 2L))
    },
    fmin = 0,
    xmin = c(rep(1, 99L), 0),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      a <- arrow(par)
      n <- length(par)
      out <- a$diagonal * v
      out[-n] <- out[-n] + a$cross * v[n]
      out[n] <- out[n] + sum(a$cross * v[-n])
      out
    }
  )
}
