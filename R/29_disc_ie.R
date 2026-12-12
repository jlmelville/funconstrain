#' Discrete Integral Equation Function
#'
#' Test function 29 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of summand
#'   functions `m = n`.
#' - Minima: `f = 0` for every valid `n` (at the same location as
#'   [disc_bv()]). The returned `fmin` is this dimension-independent value,
#'   while the returned `xmin` is the `n = 5` example.
#'
#' The number of parameters, `n`, in the objective function is not
#' specified when invoking this function. It is implicitly set by the length of
#' the parameter vector passed to the objective and gradient functions that this
#' function creates. See the 'Examples' section.
#'
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Moré, J. J., & Cosnard, M. Y. (1979).
#' Numerical solution of nonlinear equations.
#' *ACM Transactions on Mathematical Software (TOMS)*, *5*(1), 64-85.
#' <https://doi.org/10.1145/355815.355820>
#'
#' @examples
#' d_ie <- disc_ie()
#' # 6 variable problem using the standard starting point
#' x0_6 <- d_ie$x0(6)
#' res_6 <- stats::optim(x0_6, d_ie$fn, d_ie$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(d_ie$x0(8), d_ie$fn, d_ie$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), d_ie$fn, d_ie$gr,
#'                       method = "L-BFGS-B")
#' @export
disc_ie <- function() {
  # Multiply by K[i,j] = min(t[i], t[j]) * (1 - max(t[i], t[j])).
  # Accumulate both directions directly: a total-minus-prefix suffix can lose
  # the small terms near the end of the vector.
  integral_sum <- function(values, t) {
    prefix <- cumsum(t * values)
    suffix <- rev(cumsum(rev((1 - t) * values)))
    (1 - t) * prefix + t * c(suffix[-1], 0)
  }

  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Discrete Integral Equation")
      h <- 1 / (n + 1)
      tii <- seq_len(n) * h
      pt1 <- par + tii + 1
      pt13 <- pt1 * pt1 * pt1
      fi <- par + 0.5 * h * integral_sum(pt13, tii)
      fsum <- sum(fi * fi)
      names(fsum) <- names(par)[1L]
      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Discrete Integral Equation")
      h <- 1 / (n + 1)
      tii <- seq_len(n) * h
      pt1 <- par + tii + 1
      pt12 <- pt1 * pt1
      fi <- par + 0.5 * h * integral_sum(pt12 * pt1, tii)
      as.vector(2 * fi + 3 * h * pt12 * integral_sum(fi, tii))
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Discrete Integral Equation")
      h <- 1 / (n + 1)
      t <- seq_len(n) * h
      z <- x + t + 1
      residual <- x + 0.5 * h * integral_sum(z^3, t)
      d <- 1.5 * h * z^2

      # J = I + K diag(d). Apply J' to each column of J using the
      # linear-time integral sums, and mirror the populated triangle.
      hessian <- matrix(0, n, n)
      for (j in seq_len(n)) {
        v <- d[j] * pmin(t, t[j]) * (1 - pmax(t, t[j]))
        v[j] <- v[j] + 1
        column <- 2 * (v + d * integral_sum(v, t))
        rows <- j:n
        hessian[rows, j] <- column[rows]
        hessian[j, rows] <- column[rows]
      }

      # Only the diagonal receives curvature from the cubic residuals.
      diag(hessian) <- diag(hessian) + 6 * h * z * integral_sum(residual, t)
      hessian
    },
    fg = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Discrete Integral Equation")
      h <- 1 / (n + 1)
      tii <- seq_len(n) * h
      pt1 <- par + tii + 1
      pt12 <- pt1 * pt1
      fi <- par + 0.5 * h * integral_sum(pt12 * pt1, tii)
      fsum <- sum(fi * fi)
      names(fsum) <- names(par)[1L]
      grad <- as.vector(2 * fi + 3 * h * pt12 * integral_sum(fi, tii))

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 35) {
      n <- validate_dimension(n, "Discrete Integral Equation")
      t <- seq_len(n) / (n + 1)
      t * (t - 1)
    },
    fmin = 0,
    xmin = c(-0.07502213, -0.1319762, -0.1648488, -0.1646647, -0.1174177), # n=5 case
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Discrete Integral Equation")
      h <- 1 / (n + 1)
      t <- seq_len(n) * h
      u <- par + t + 1
      r <- par + 0.5 * h * integral_sum(u^3, t)
      dr <- v + 1.5 * h * integral_sum(u^2 * v, t)
      change <- 2 * u * v * integral_sum(r, t) + u^2 * integral_sum(dr, t)
      2 * dr + 3 * h * change
    }
  )
}
