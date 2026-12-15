#' Qing function
#'
#' The CUTEst problem QING has `m = n` residuals, each involving
#' just one parameter. Its Hessian is diagonal.
#' \deqn{\sum_{i=1}^n (x_i^2 - i)^2}
#' Use `n >= 1` (default 100). The starting point is all ones.
#'
#' @section Minima:
#' Either sign of \eqn{\sqrt{i}} makes the ith residual zero.
#' There are \eqn{2^n} global minimizers with `fmin = 0`.
#' The stored `xmin` uses the positive roots for `n = 100`.
#' The origin also has zero gradient, but is a strict local maximum.
#'
#' @template factory-return
#' @references
#' [CUTEst QING definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/QING.SIF), based on the SciPy global
#' optimization benchmarks.
#' @examples
#' p <- qing()
#' p$fg(p$x0(3))
#' p$fn(c(1, -sqrt(2), sqrt(3)))
#' p$hvp(numeric(3), 1:3)
#' @export
qing <- function() {
  parameters <- function(par) {
    validate_dimension(length(par), "QING")
    promote_integer(par)
  }
  residuals <- function(x) x^2 - seq_along(x)
  diagonal <- function(x) 12 * x^2 - 4 * seq_along(x)

  list(
    fn = function(par) sum(residuals(parameters(par))^2),
    gr = function(par) {
      x <- parameters(par)
      4 * x * residuals(x)
    },
    he = function(par) diag(diagonal(parameters(par)), nrow = length(par)),
    fg = function(par) {
      x <- parameters(par)
      r <- residuals(x)
      list(fn = sum(r^2), gr = 4 * x * r)
    },
    x0 = function(n = 100L) rep(1, validate_dimension(n, "QING")),
    fmin = 0,
    xmin = sqrt(seq_len(100L)),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      diagonal(parameters(par)) * v
    }
  )
}
