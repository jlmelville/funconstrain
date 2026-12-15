#' SINQUAD function
#'
#' The CUTEst problem SINQUAD couples every interior parameter to
#' the first and last parameters. Write
#' \eqn{s_i=x_i^2-x_1^2+\sin(x_i-x_n)} for each interior term.
#' The objective is
#' \deqn{(x_1-1)^4 + (x_n^2-x_1^2)^2 + \sum_{i=2}^{n-1}s_i.}
#' Use `n >= 2` (default 100). All parameters start at 0.1.
#' At `n = 2` the sum is empty.
#'
#' This follows the historical interpretation preserved by CUTEst as
#' SINQUAD. The interior terms enter the sum directly. The separate
#' [SINQUAD2 problem](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/SINQUAD2.SIF)
#' squares those terms. For example, at \eqn{(1,0,1)} SINQUAD gives
#' \eqn{-1-\sin(1)}.
#'
#' @section Minima:
#' No reference solution is stored. The factory returns `NA` for `fmin`
#' and a length-100 vector of missing values for `xmin`.
#'
#' @template factory-return
#' @references
#' N. I. M. Gould, [CUTEst SINQUAD definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/SINQUAD.SIF).
#' @examples
#' p <- sinquad()
#' p$fg(c(1, 0, 1))
#' p$hvp(p$x0(4), 1:4)
#' @export
sinquad <- function() {
  terms_at <- function(par) {
    n <- validate_dimension(length(par), "SINQUAD", min = 2L)
    x <- unname(promote_integer(par))
    a <- x[1L]
    b <- x[n]
    mid <- x[-c(1L, n)]
    list(a = a, b = b, mid = mid, d = (b - a) * (b + a), angle = mid - b)
  }

  value <- function(z) {
    interior <- (z$mid - z$a) * (z$mid + z$a) + sin(z$angle)
    (z$a - 1)^4 + z$d^2 + sum(interior)
  }

  gradient <- function(z) {
    w <- cos(z$angle)
    c(
      4 * (z$a - 1)^3 - 2 * z$a * (2 * z$d + length(w)),
      2 * z$mid + w,
      4 * z$b * z$d - sum(w)
    )
  }

  # Only the last row and column have off-diagonal entries.
  arrow <- function(z) {
    s <- sin(z$angle)
    d <- c(
      12 * (z$a - 1)^2 + 8 * z$a^2 - 4 * z$d - 2 * length(s),
      2 - s,
      8 * z$b^2 + 4 * z$d - sum(s)
    )
    list(diagonal = d, cross = c(-8 * z$a * z$b, s))
  }

  list(
    fn = function(par) value(terms_at(par)),
    gr = function(par) gradient(terms_at(par)),
    he = function(par) {
      a <- arrow(terms_at(par))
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
      rep(0.1, validate_dimension(n, "SINQUAD", min = 2L))
    },
    fmin = NA_real_,
    xmin = rep(NA_real_, 100L),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      a <- arrow(terms_at(par))
      n <- length(par)
      a$diagonal * v + c(a$cross * v[n], sum(a$cross * v[-n]))
    }
  )
}
