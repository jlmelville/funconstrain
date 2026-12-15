#' Linear Function - Rank 1 with Zero Columns and Rows
#'
#' Test function 34 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of
#'   summand functions `m >= n`.
#' - Minima: For `3 <= n <= m`, `f = (m * m  + 3 * m - 6) /
#'   (2 * (2 * m - 3))` at any set of points `x[j]` with `j = 2, ..., n - 1`
#'   where the sum of `j * x[j] = 3 / (2 * m - 3)`. For `n = 1` or `n = 2`,
#'   the interior index set is empty and the objective is identically `f = m`.
#'   The returned `fmin` is the `m = 100` value and applies only for
#'   `3 <= n <= m`; the returned `xmin` is the `n = 5, m = 100` example.
#'
#' The number of parameters, `n`, in the objective function is not
#' specified when invoking this function. It is implicitly set by the length of
#' the parameter vector passed to the objective and gradient functions that this
#' function creates. See the 'Examples' section.
#'
#' @param m Number of summand functions in the objective function. Should be
#'   equal to or greater than `n`.
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' @examples
#' linr1z <- linfun_r1z(m = 10)
#' # 6 variable problem using the standard starting point
#' x0_6 <- linr1z$x0(n = 6)
#' res_6 <- stats::optim(x0_6, linr1z$fn, linr1z$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(linr1z$x0(8), linr1z$fn, linr1z$gr, method =
#' "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), linr1z$fn, linr1z$gr,
#'                       method = "L-BFGS-B")
#' # Use 20 summand functions
#' linr1z_m20 <- linfun_r1z(m = 20)
#' # Repeat 4 parameter optimization with new test function
#' res_n4_m20 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), linr1z_m20$fn,
#' linr1z_m20$gr, method = "L-BFGS-B")
#' @export
linfun_r1z <- function(m = 100) {
  m <- validate_dimension(
    m,
    "Linear Function - Rank 1 with Zero Columns and Rows",
    label = "m"
  )

  list(
    m = m,
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Linear Function - Rank 1 with Zero Columns and Rows"
      )
      if (m < n) {
        stop(
          "Linear Function - Rank 1 with Zero Columns and Rows:",
          " m must be >= n"
        )
      }
      interior <- if (n > 2) 2:(n - 1) else integer(0)
      sum_jx <- rank_one_sum(interior, par[interior])
      fi <- 0:(m - 1) * sum_jx - 1
      fi[c(1, m)] <- -1
      sum(fi * fi)
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Linear Function - Rank 1 with Zero Columns and Rows"
      )
      if (m < n) {
        stop(
          "Linear Function - Rank 1 with Zero Columns and Rows:",
          " m must be >= n"
        )
      }
      interior <- if (n > 2) 2:(n - 1) else integer(0)
      sum_jx <- rank_one_sum(interior, par[interior])
      fi <- 0:(m - 1) * sum_jx - 1
      fi[c(1, m)] <- -1

      residual_interior <- if (m > 2) 2:(m - 1) else integer(0)
      sum_jf <- sum((residual_interior - 1) * fi[residual_interior])
      grad <- rep(0, n)
      grad[interior] <- 2 * interior * sum_jf
      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(
        length(x),
        "Linear Function - Rank 1 with Zero Columns and Rows"
      )
      if (m < n) {
        stop(
          "Linear Function - Rank 1 with Zero Columns and Rows:",
          " m must be >= n"
        )
      }
      h <- matrix(0.0, nrow = n, ncol = n)
      s1 <- 0.0
      if (m > 2) {
        for (i in 2:(m - 1)) {
          s1 <- s1 + (i - 1)^2
        }
      }
      s1 <- 2.0 * s1

      for (j in 1:n) {
        for (i in 1:j) {
          if ((i == 1) || (i == n) || (j == 1) || (j == n)) {
            h[i, j] <- 0.0
          } else {
            h[i, j] <- i * j * s1
          }
        }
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
      n <- validate_dimension(
        length(par),
        "Linear Function - Rank 1 with Zero Columns and Rows"
      )
      if (m < n) {
        stop(
          "Linear Function - Rank 1 with Zero Columns and Rows:",
          " m must be >= n"
        )
      }
      interior <- if (n > 2) 2:(n - 1) else integer(0)
      sum_jx <- rank_one_sum(interior, par[interior])
      fi <- 0:(m - 1) * sum_jx - 1
      fi[c(1, m)] <- -1
      fsum <- sum(fi * fi)

      residual_interior <- if (m > 2) 2:(m - 1) else integer(0)
      sum_jf <- sum((residual_interior - 1) * fi[residual_interior])
      grad <- rep(0, n)
      grad[interior] <- 2 * interior * sum_jf

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 45) {
      n <- validate_dimension(
        n,
        "Linear Function - Rank 1 with Zero Columns and Rows"
      )
      if (m < n) {
        stop(
          "Linear Function - Rank 1 with Zero Columns and Rows:",
          " m must be >= n"
        )
      }
      rep(1, n)
    },
    # The first active column has weight 2 at n = 5, m = 100.
    fmin = (100^2 + 3 * 100 - 6) / (2 * 197),
    xmin = c(0, 3 / (2 * 197), 0, 0, 0),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      n <- validate_dimension(
        length(par),
        "Linear Function - Rank 1 with Zero Columns and Rows"
      )
      if (m < n) {
        stop(
          "Linear Function - Rank 1 with Zero Columns and Rows:",
          " m must be >= n"
        )
      }
      j <- if (n > 2) 2:(n - 1) else integer(0)
      k <- max(0, m - 2)
      scale <- k * (k + 1) * (2 * k + 1) / 3
      out <- numeric(n)
      out[j] <- scale * rank_one_sum(j, v[j]) * j
      out
    }
  )
}
