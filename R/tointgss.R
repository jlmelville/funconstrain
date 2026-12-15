#' Toint's Gaussian function
#'
#' In the CUTEst problem TOINTGSS each term depends on three consecutive
#' parameters. Write \eqn{u_i=x_i-x_{i+1}}, \eqn{w_i=x_{i+2}} and
#' \eqn{c=10/(n-2)}. The objective is
#' \deqn{\sum_{i=1}^{n-2}(c+w_i^2)
#' \left(2-\exp\left(-\frac{u_i^2}{0.1+w_i^2}\right)\right).}
#' Use `n >= 3` (default 100). All parameters start at three.
#' R evaluates both `0.1` and `10 / (n - 2)` in double precision.
#' Rounding these constants during SIF decoding or compilation can give
#' slightly different values and derivatives.
#'
#' @section Minima:
#' Each term is at least \eqn{10/(n-2)} because the exponential is
#' at most one. The zero vector attains `fmin = 10` for every supported
#' `n`. The stored `xmin` has length 100. For `n = 3`, any point
#' \eqn{(a,a,0)} also attains the minimum.
#'
#' @template factory-return
#' @references
#' Ph. L. Toint (1983), *Test problems for partially separable optimization
#' and results for the routine PSPMIN*, Report 83/4, FUNDP, Namur, problem 21.
#' See the [CUTEst TOINTGSS definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/TOINTGSS.SIF).
#' @examples
#' p <- tointgss()
#' p$fg(p$x0(3))
#' p$hvp(numeric(3), 1:3)
#' @export
tointgss <- function() {
  terms_at <- function(par) {
    n <- validate_dimension(length(par), "TOINTGSS", min = 3L)
    x <- unname(promote_integer(par))
    i <- seq_len(n - 2L)
    u <- x[i] - x[i + 1L]
    w <- x[i + 2L]
    a <- 10 / (n - 2L) + w^2
    t <- 0.1 + w^2
    q <- u^2 / t
    list(u = u, w = w, a = a, t = t, q = q, e = exp(-q))
  }

  value <- function(z) sum(z$a * (2 - z$e))

  # Each (u, w) pair contributes (du, -du, dw) to its three coordinates.
  distribute <- function(du, dw) c(du, 0, 0) - c(0, du, 0) + c(0, 0, dw)

  gradient <- function(z) {
    ae <- z$a * z$e
    du <- ae * (2 * z$u / z$t)
    dw <- 2 * z$w * (2 - z$e - ae * z$q / z$t)
    distribute(du, dw)
  }

  # Three distinct entries of the Hessian of a single term in (u, w).
  curvature <- function(z) {
    qu <- 2 * z$u / z$t
    qw <- -2 * z$w * z$q / z$t
    qww <- -2 * (z$q + 2 * z$w * qw) / z$t
    ae <- z$a * z$e
    list(
      uu = ae * (2 / z$t - qu^2),
      uw = z$e * qu * (2 * z$w - z$a * (2 * z$w / z$t + qw)),
      ww = 2 * (2 - z$e) + 4 * z$w * z$e * qw + ae * (qww - qw^2)
    )
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      b <- curvature(terms_at(par))
      h <- diag(c(b$uu, 0, 0) + c(0, b$uu, 0) + c(0, 0, b$ww))
      off <- -c(b$uu, 0) - c(0, b$uw)
      i <- seq_along(off)
      h[cbind(i, i + 1L)] <- off
      h[cbind(i + 1L, i)] <- off
      j <- seq_along(b$uw)
      h[cbind(j, j + 2L)] <- b$uw
      h[cbind(j + 2L, j)] <- b$uw
      h
    },
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = function(n = 100L) {
      rep(3, validate_dimension(n, "TOINTGSS", min = 3L))
    },
    fmin = 10,
    xmin = numeric(100L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      b <- curvature(terms_at(par))
      i <- seq_along(b$uu)
      du <- v[i] - v[i + 1L]
      dw <- v[i + 2L]
      distribute(b$uu * du + b$uw * dw, b$uw * du + b$ww * dw)
    }
  )
}
