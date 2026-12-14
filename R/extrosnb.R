#' EXTROSNB nonseparable Rosenbrock function
#'
#' The CUTEst problem EXTROSNB penalizes the difference between each
#' parameter after the first and the square of its predecessor. Only the
#' first parameter has a separate penalty for deviating from one.
#' \deqn{(x_1-1)^2 + 100 \sum_{i=1}^{n-1}(x_{i+1}-x_i^2)^2}
#'
#' Use `n >= 2` (default 100), with `m = n` residuals. The starting point
#' is all negative ones. For `n = 2` the objective agrees with [rosen()].
#' For larger dimensions, the overlapping pairs form a single chain.
#' The MGH problem [ex_rosen()] uses independent pairs.
#'
#' @section Minima:
#' The first residual vanishes at \eqn{x_1 = 1}. Each successive residual
#' then requires the next parameter to equal one. Thus `fmin = 0` for
#' every supported `n`. The stored all-ones `xmin` has length 100.
#'
#' At the minimum, a direction \eqn{v} whose entries double at each step
#' leaves every link unchanged to first order. The Hessian-vector product
#' is \eqn{(2v_1, 0, \ldots, 0)}. For a long chain this gives very little
#' curvature along the corresponding unit vector.
#'
#' @template factory-return
#' @references
#' Ph. L. Toint (1983), *Test problems for partially separable optimization
#' and results for the routine PSPMIN*, Report 83/4, FUNDP, Namur, problem 10.
#' See the [CUTEst EXTROSNB definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/EXTROSNB.SIF).
#' @examples
#' p <- extrosnb()
#' p$fg(p$x0(3))
#' p$hvp(c(1, 1, 1), c(1, 2, 4))
#' @export
extrosnb <- function() {
  terms_at <- function(par) {
    n <- validate_dimension(length(par), "EXTROSNB", min = 2L)
    x <- unname(promote_integer(par))
    left <- x[-n]
    list(first = x[1] - 1, left = left, delta = x[-1L] - left^2)
  }

  value <- function(z) z$first^2 + 100 * sum(z$delta^2)

  gradient <- function(z) {
    c(2 * z$first, 200 * z$delta) - c(400 * z$left * z$delta, 0)
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      z <- terms_at(par)
      i <- seq_along(z$left)
      d <- c(2, rep(200, length(i)))
      d[i] <- d[i] + 800 * z$left^2 - 400 * z$delta
      h <- diag(d)
      h[cbind(i, i + 1L)] <- -400 * z$left
      h[cbind(i + 1L, i)] <- -400 * z$left
      h
    },
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = function(n = 100L) {
      rep(-1, validate_dimension(n, "EXTROSNB", min = 2L))
    },
    fmin = 0,
    xmin = rep(1, 100L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      z <- terms_at(par)
      # Differentiate the two contributions to the gradient along v.
      left <- v[-length(v)]
      change <- v[-1L] - 2 * z$left * left
      c(2 * v[1], 200 * change) -
        c(400 * (left * z$delta + z$left * change), 0)
    }
  )
}
