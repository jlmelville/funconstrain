#' CURLY10, CURLY20 and CURLY30 quartics
#'
#' The number in each CUTEst name gives the width \eqn{k}. Each window
#' includes its starting parameter and up to \eqn{k} more, so a full window
#' contains \eqn{k + 1} parameters. The final windows get progressively shorter.
#' The window sums are
#' \deqn{q_i = \sum_{j=i}^{\min(i+k,n)} x_j.}
#' The objective is
#' \deqn{F(x) = \sum_{i=1}^n (q_i^4 - 20 q_i^2 - 0.1 q_i).}
#'
#' Use `n >= 1` (default 100). There is no residual count `m`.
#' The initial value of parameter \eqn{i} is \eqn{10^{-4} i / (n+1)}.
#'
#' @section Minima:
#' Both stored references apply to `n = 100`. For any `n`, let \eqn{r} be
#' the positive root of \eqn{4 r^3 - 40 r - 0.1 = 0}. The quartic is smaller
#' at a positive argument than at its negative and has just one positive
#' stationary point. Start with a zero vector. Set the last entry to
#' \eqn{r}, then step backwards by \eqn{k+1} positions at a time, setting
#' each entry you visit to \eqn{r}. Every window then sums to \eqn{r},
#' giving the minimum \eqn{n(r^4 - 20 r^2 - 0.1 r)}.
#'
#' @template factory-return
#' @references
#' N. I. M. Gould, CUTEst
#' [CURLY10](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/CURLY10.SIF),
#' [CURLY20](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/CURLY20.SIF)
#' and [CURLY30](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/CURLY30.SIF).
#' @examples
#' p <- curly10()
#' x <- p$x0(40)
#' p$fn(x)
#' v <- cos(seq_along(x))
#' p$hvp(x, v)[1:3]
#' @export
curly10 <- function() curly_problem(10L)

#' @rdname curly10
#' @export
curly20 <- function() curly_problem(20L)

#' @rdname curly10
#' @export
curly30 <- function() curly_problem(30L)

curly_problem <- function(k) {
  title <- paste0("CURLY", k)

  # Accumulate locally so an earlier large entry cannot erase a later sum.
  windows <- function(x) {
    n <- length(x)
    q <- x
    for (j in seq_len(min(k, n - 1L))) {
      i <- seq_len(n - j)
      q[i] <- q[i] + x[i + j]
    }
    q
  }

  sums_at <- function(par) {
    validate_dimension(length(par), title)
    windows(promote_integer(par))
  }

  # Transposing the window operator changes forward sums to backward sums.
  distribute <- function(z) rev(windows(rev(z)))
  value <- function(q) sum(q^4 - 20 * q^2 - 0.1 * q)
  gradient <- function(q) distribute(4 * q * (q^2 - 10) - 0.1)

  root <- 3.163526919789791
  xmin <- numeric(100L)
  xmin[seq.int(100L, 1L, by = -(k + 1L))] <- root

  list(
    fn = function(par) value(sums_at(par)),
    gr = function(par) gradient(sums_at(par)),
    he = function(par) {
      curvature <- 12 * sums_at(par)^2 - 40
      n <- length(par)
      h <- matrix(0, n, n)
      for (i in seq_len(n)) {
        j <- i:min(i + k, n)
        h[j, j] <- h[j, j] + curvature[i]
      }
      h
    },
    fg = function(par) {
      q <- sums_at(par)
      list(fn = value(q), gr = gradient(q))
    },
    x0 = function(n = 100L) {
      validate_dimension(n, title)
      1e-4 * seq_len(n) / (n + 1)
    },
    fmin = 100 * value(root),
    xmin = xmin,
    hvp = function(par, v) {
      v <- product_direction(par, v)
      curvature <- 12 * sums_at(par)^2 - 40
      distribute(curvature * windows(v))
    }
  )
}
