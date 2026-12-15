#' Seven-diagonal Broyden function
#'
#' BROYDN7D combines the [broyden_tri()] equations with sums of pairs
#' from opposite halves of the parameter vector. Use an even `n >= 2`
#' (default 100). All parameters start at one.
#'
#' With \eqn{x_0=x_{n+1}=0}, let
#' \eqn{r_i=(3-2x_i)x_i + 1 - x_{i-1} - 2x_{i+1}}.
#' The objective is
#' \deqn{\sum_{i=1}^n |r_i|^{7/3} +
#'       \sum_{i=1}^{n/2} |x_i + x_{i+n/2}|^{7/3}.}
#' The exponent is exactly \eqn{7/3} here. Compiling the SIF expression
#' in single precision can slightly change the result.
#'
#' @section Minima:
#' The SIF file lists a rounded solution value without specifying its
#' dimension. No reference is stored. The factory returns `NA` for `fmin`
#' and 100 missing values for `xmin`.
#'
#' @template factory-return
#' @references
#' Ph. L. Toint (1978), *Some numerical results using a sparse matrix
#' updating formula in unconstrained optimization*, Mathematics of
#' Computation 32, 839-852.
#' See the [CUTEst BROYDN7D definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/BROYDN7D.SIF).
#' @examples
#' p <- broydn7d()
#' p$fg(p$x0(10))
#' p$hvp(p$x0(10), 1:10)
#' @export
broydn7d <- function() {
  check_n <- function(n) {
    validate_dimension(n, "BROYDN7D", min = 2L, multiple = 2L)
  }

  terms_at <- function(par) {
    n <- check_n(length(par))
    x <- unname(promote_integer(par))
    i <- seq_len(n / 2)
    r <- (3 - 2 * x) * x + 1 - c(0, x[-n]) - 2 * c(x[-1L], 0)
    list(r = r, s = x[i] + x[i + n / 2], d = 3 - 4 * x)
  }

  value <- function(z) sum(abs(z$r)^(7 / 3)) + sum(abs(z$s)^(7 / 3))

  slope <- function(t) (7 / 3) * t * abs(t)^(1 / 3)

  gradient <- function(z) {
    g <- slope(z$r)
    z$d * g - c(g[-1L], 0) - 2 * c(0, g[-length(g)]) + rep(slope(z$s), 2L)
  }

  bands <- function(z) {
    # The tridiagonal Jacobian contributes J' diag(w) J. Only its
    # diagonal depends on x, giving the additional -4 * slope(r).
    n <- length(z$r)
    w <- (28 / 9) * abs(z$r)^(1 / 3)
    far <- (28 / 9) * abs(z$s)^(1 / 3)
    diagonal <- z$d^2 *
      w +
      4 * c(0, w[-n]) +
      c(w[-1L], 0) -
      4 * slope(z$r) +
      rep(far, 2L)
    wd <- w * z$d
    list(
      diagonal = diagonal,
      off = list(-2 * wd[-n] - wd[-1L], 2 * w[-c(1L, n)], far)
    )
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) band_hessian(bands(terms_at(par))),
    fg = function(par) {
      z <- terms_at(par)
      list(fn = value(z), gr = gradient(z))
    },
    x0 = function(n = 100L) rep(1, check_n(n)),
    fmin = NA_real_,
    xmin = rep(NA_real_, 100L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      band_product(bands(terms_at(par)), v)
    }
  )
}
