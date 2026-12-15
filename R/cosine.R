#' COSINE function
#'
#' The CUTEst problem COSINE sums one cosine for each adjacent pair
#' of parameters. Its Hessian is tridiagonal.
#' \deqn{\sum_{i=1}^{n-1}\cos(x_i^2 - x_{i+1}/2)}
#' Use `n >= 2` (default 100). The starting point is all ones.
#'
#' @section Minima:
#' Each cosine is at least \eqn{-1}. Setting all entries to
#' \eqn{1/4 + \sqrt{\pi + 1/16}} makes each argument equal to
#' \eqn{\pi}, so the minimum is \eqn{1-n}. The stored `fmin = -99`
#' and `xmin` both describe `n = 100`.
#'
#' @template factory-return
#' @references
#' N. I. M. Gould (1996), [CUTEst COSINE definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/COSINE.SIF).
#' @examples
#' p <- cosine()
#' p$fg(p$x0(2))
#' p$hvp(p$x0(2), 1:2)
#' @export
cosine <- function() {
  terms_at <- function(par) {
    n <- validate_dimension(length(par), "COSINE", min = 2L)
    x <- unname(promote_integer(par))
    left <- x[-n]
    list(left = left, angle = left^2 - x[-1L] / 2)
  }

  value <- function(z) sum(cos(z$angle))

  gradient <- function(z) {
    s <- sin(z$angle)
    c(-2 * z$left * s, 0) + c(0, s / 2)
  }

  bands <- function(z) {
    w <- cos(z$angle)
    left <- -2 * sin(z$angle) - 4 * z$left^2 * w
    list(d = c(left, 0) - c(0, w / 4), off = z$left * w)
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      b <- bands(terms_at(par))
      i <- seq_along(b$off)
      h <- diag(b$d)
      h[cbind(i, i + 1L)] <- b$off
      h[cbind(i + 1L, i)] <- b$off
      h
    },
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = function(n = 100L) {
      rep(1, validate_dimension(n, "COSINE", min = 2L))
    },
    fmin = -99,
    xmin = rep(1 / 4 + sqrt(pi + 1 / 16), 100L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      b <- bands(terms_at(par))
      b$d * v + c(b$off * v[-1L], 0) + c(0, b$off * v[-length(v)])
    }
  )
}
