#' Trigonometric Function
#'
#' Test function 26 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of summand
#'   functions `m = n`.
#' - Minima: `f = 0` at `rep(0, n)` for every valid `n`, but there are many
#'   others. The returned `fmin` is this dimension-independent value, while
#'   the returned `xmin` is the `n = 4` example.
#'
#' The number of parameters, `n`, in the objective function is not
#' specified when invoking this function. It is implicitly set by the length of
#' the parameter vector passed to the objective and gradient functions that this
#' function creates. See the 'Examples' section.
#'
#' @note It seems to be extremely difficult to reach the global minimum for
#' any `n` from the starting location using the typical gradient-based
#' methods (e.g. conjugate gradient, BFGS, L-BFGS).
#'
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Spedicato, E. (1975).
#' *Computational experience with quasi-Newton algorithms for minimization
#' problems of moderately large size* (Report CISE-N-175).
#' Segrate, Milano: Computing Center, CISE.
#'
#' @examples
#' trig <- trigon()
#' # 6 variable problem using the standard starting point
#' x0_6 <- trig$x0(6)
#' res_6 <- stats::optim(x0_6, trig$fn, trig$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(trig$x0(8), trig$fn, trig$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), trig$fn, trig$gr,
#'                       method = "L-BFGS-B")
#' @export
trigon <- function() {
  list(
    m = 30,
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Trigonometric")

      cos_sum <- sum(cos(par))
      fi <- n - cos_sum + 1:n * (1 - cos(par)) - sin(par)
      sum(fi * fi)
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Trigonometric")
      cosx <- cos(par)
      sinx <- sin(par)
      cos_sum <- sum(cosx)
      fi <- n - cos_sum + 1:n * (1 - cosx) - sinx

      2 * (fi * (1:n * sinx - cosx) + sinx * sum(fi))
    },
    he = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Trigonometric")
      h <- matrix(0.0, nrow = n, ncol = n)

      s1 <- 0.0
      for (j in 1:n) {
        h[j, j] <- sin(par[j])
        s1 <- s1 + cos(par[j])
      }
      s2 <- 0.0
      for (j in 1:n) {
        th <- cos(par[j])
        t <- (n + j) - h[j, j] - s1 - j * th
        s2 <- s2 + t
        if (j > 1) {
          for (k in (1:(j - 1))) {
            h[k, j] <- 2.0 *
              (sin(par[k]) *
                ((n + j + k) * h[j, j] - th) -
                h[j, j] * cos(par[k]))
          }
        }
        h[j, j] <- (j * (j + 2) + n) *
          h[j, j]^2 +
          th * (th - (2 * j + 2) * h[j, j]) +
          t * (j * th + h[j, j])
      }

      for (j in 1:n) {
        h[j, j] <- 2.0 * (h[j, j] + cos(par[j]) * s2)
      }
      if (n > 1) {
        for (j in 1:(n - 1)) {
          # symmetrize
          for (k in (j + 1):n) {
            h[k, j] <- h[j, k]
          }
        }
      }
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Trigonometric")
      cosx <- cos(par)
      sinx <- sin(par)
      cos_sum <- sum(cosx)
      fi <- n - cos_sum + 1:n * (1 - cosx) - sinx

      fsum <- sum(fi * fi)
      grad <- 2 * (fi * (1:n * sinx - cosx) + sinx * sum(fi))

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 30) {
      n <- validate_dimension(n, "Trigonometric")
      rep(1 / n, n)
    },
    fmin = 0,
    xmin = rep(0, 4), # n=4 example. MANY OTHERS!!
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Trigonometric")
      j <- seq_len(n)
      sinx <- sin(par)
      cosx <- cos(par)
      r <- n - sum(cosx) + j * (1 - cosx) - sinx
      d <- j * sinx - cosx
      dr <- sum(sinx * v) + d * v
      curvature <- (j * cosx + sinx) * r + cosx * sum(r)
      2 * (d * dr + sinx * sum(dr) + v * curvature)
    }
  )
}
