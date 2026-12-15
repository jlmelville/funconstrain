#' Dixon-Maany function, version L
#'
#' Use a multiple of three `n >= 3` (default 90). All parameters start
#' at two. In the CUTEst definition, \eqn{M=n/3} is a block size.
#' There is no residual count `m`.
#'
#' Write \eqn{w_i=(i/n)^2}. The objective is
#' \deqn{1+\sum_{i=1}^n w_i x_i^2 + 0.26
#'       \sum_{i=1}^{n-1} x_i^2 (x_{i+1}+x_{i+1}^2)^2}
#' \deqn{\quad + 0.26 \sum_{i=1}^{2M} x_i^2 x_{i+M}^4
#'       + 0.26 \sum_{i=1}^M w_i x_i x_{i+2M}.}
#'
#' @section Minima:
#' The zero vector attains `fmin = 1` for every supported size.
#' The cross term for each pair \eqn{(i,i+2M)} is bounded in magnitude
#' by \eqn{0.13 w_i (x_i^2+x_{i+2M}^2)}. Since the weights increase,
#' the quadratic part is positive definite. The stored `xmin` has length 90.
#'
#' @template factory-return
#' @references
#' L. C. W. Dixon and Z. Maany (1988), *A family of test problems with
#' sparse Hessians for unconstrained optimization*, TR 206, Numerical
#' Optimization Centre, Hatfield Polytechnic.
#' See the [CUTEst DIXMAANL definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DIXMAANL.SIF).
#' @examples
#' p <- dixmaanl()
#' p$fg(p$x0(6))
#' p$hvp(numeric(6), 1:6)
#' @export
dixmaanl <- function() {
  check_n <- function(n) {
    validate_dimension(n, "DIXMAANL", min = 3L, multiple = 3L)
  }

  terms_at <- function(par) {
    n <- check_n(length(par))
    x <- unname(promote_integer(par))
    k <- n / 3
    i <- seq_len(k)
    w <- (seq_len(n) / n)^2

    # Both nonlinear sums contain x_i^2 * f(x_j)^2 with f'' = 2.
    pair <- function(gap, shift) {
      left <- seq_len(n - gap)
      right <- left + gap
      y <- x[right]
      list(i = left, j = right, f = y * (y + shift), df = 2 * y + shift)
    }
    list(
      x = x,
      w = w,
      i = i,
      j = i + 2 * k,
      cross = 0.26 * w[i],
      pairs = list(pair(1, 1), pair(k, 0))
    )
  }

  value <- function(z) {
    x <- z$x
    result <- 1 + sum(z$w * x^2) + sum(z$cross * x[z$i] * x[z$j])
    for (p in z$pairs) {
      result <- result + 0.26 * sum((x[p$i] * p$f)^2)
    }
    result
  }

  gradient <- function(z) {
    x <- z$x
    g <- 2 * z$w * x
    g[z$i] <- g[z$i] + z$cross * x[z$j]
    g[z$j] <- g[z$j] + z$cross * x[z$i]
    for (p in z$pairs) {
      u <- x[p$i]
      g[p$i] <- g[p$i] + 0.52 * u * p$f^2
      g[p$j] <- g[p$j] + 0.52 * u^2 * p$f * p$df
    }
    g
  }

  bands <- function(z) {
    d <- 2 * z$w
    off <- list(z$cross)
    for (p in z$pairs) {
      u <- z$x[p$i]
      d[p$i] <- d[p$i] + 0.52 * p$f^2
      d[p$j] <- d[p$j] + 0.52 * u^2 * (p$df^2 + 2 * p$f)
      off[[length(off) + 1L]] <- 1.04 * u * p$f * p$df
    }
    list(diagonal = d, off = off)
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) band_hessian(bands(terms_at(par))),
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = function(n = 90L) rep(2, check_n(n)),
    fmin = 1,
    xmin = numeric(90L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      band_product(bands(terms_at(par)), v)
    }
  )
}
