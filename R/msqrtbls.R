#' Dense matrix square root by least squares
#'
#' In MSQRTBLS, the \eqn{n=p^2} parameters fill a square matrix \eqn{X}
#' one row at a time. Use a perfect square `n >= 9` (default 100).
#' The `n` residuals are the entries of \eqn{X^2 - B^2}, where both
#' squares are matrix products. The objective is
#' \deqn{\sum_{i,j} [(X^2 - B^2)_{ij}]^2.}
#'
#' Fill \eqn{S} by rows with \eqn{\sin(k^2)} for \eqn{k=1,\ldots,n}.
#' Copy \eqn{S} to \eqn{B} and set \eqn{B_{31}=0}. The starting matrix
#' is \eqn{B - 0.8 S}, so its entry in row three, column one can be
#' nonzero. The matrices here use double precision throughout. SIF
#' decoding can round the starting point and the entries of \eqn{B^2}.
#'
#' @section Minima:
#' Both \eqn{B} and \eqn{-B} attain `fmin = 0` at every supported size.
#' The stored `xmin` gives the rows of \eqn{B} for `n = 100`.
#'
#' @template factory-return
#' @references
#' Nocedal and Liu's matrix square root problem, case 1, in Buckley
#' (1989), *Test functions for unconstrained minimization*, problem 204.
#' See the [CUTEst MSQRTBLS definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/MSQRTBLS.SIF).
#' @examples
#' p <- msqrtbls()
#' x <- p$x0(49)
#' p$fn(x)
#' matrix(x, 7, byrow = TRUE)
#' @export
msqrtbls <- function() {
  order_of <- function(n) {
    p <- sqrt(validate_dimension(n, "MSQRTBLS", min = 9L))
    if (p != floor(p)) {
      stop("MSQRTBLS: n must be a perfect square")
    }
    p
  }

  root <- function(p) {
    b <- sin(seq_len(p^2)^2)
    b[2 * p + 1] <- 0
    b
  }

  terms_at <- function(par) {
    p <- order_of(length(par))
    # R fills by columns, so work with the transposes of X and B.
    x <- matrix(promote_integer(par), p)
    b <- matrix(root(p), p)
    list(x = x, r = x %*% x - b %*% b)
  }

  value <- function(z) sum(z$r^2)

  gradient <- function(z) {
    2 * as.vector(crossprod(z$x, z$r) + tcrossprod(z$r, z$x))
  }

  # Differentiate both the residual and the factors multiplying it.
  product <- function(z, v) {
    v <- matrix(v, nrow(z$x))
    dr <- z$x %*% v + v %*% z$x
    2 *
      as.vector(
        crossprod(z$x, dr) +
          tcrossprod(dr, z$x) +
          crossprod(v, z$r) +
          tcrossprod(z$r, v)
      )
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      z <- terms_at(par)
      n <- length(par)
      vapply(
        seq_len(n),
        function(i) {
          v <- numeric(n)
          v[i] <- 1
          product(z, v)
        },
        numeric(n)
      )
    },
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = function(n = 100L) {
      p <- order_of(n)
      root(p) - 0.8 * sin(seq_len(n)^2)
    },
    fmin = 0,
    xmin = root(10L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      product(terms_at(par), v)
    }
  )
}
