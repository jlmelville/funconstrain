#' Linear Function - Rank 1
#'
#' Test function 33 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of
#'   summand functions `m >= n`.
#' - Minima: `f = (m * (m - 1)) / (2 * (2 * m + 1))` at any set of
#'   points `x[j]` with `j = 1, 2, ..., n` where the sum of
#'   `j * x[j] = 3 / (2 * m + 1)`. The returned `fmin` is the `m = 100`
#'   value and applies to every valid `n` for that `m`; the returned `xmin`
#'   is the `n = 5, m = 100` example.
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
#' linr1 <- linfun_r1(m = 10)
#' # 6 variable problem using the standard starting point
#' x0_6 <- linr1$x0(n = 6)
#' res_6 <- stats::optim(x0_6, linr1$fn, linr1$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(linr1$x0(8), linr1$fn, linr1$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), linr1$fn, linr1$gr,
#'                       method = "L-BFGS-B")
#' # Use 20 summand functions
#' linr1_m20 <- linfun_r1(m = 20)
#' # Repeat 4 parameter optimization with new test function
#' res_n4_m20 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), linr1_m20$fn, linr1_m20$gr,
#' method = "L-BFGS-B")
#' @export
linfun_r1 <- function(m = 100) {
  m <- validate_dimension(m, "Linear Function - Rank 1", label = "m")

  list(
    m = m,
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Linear Function - Rank 1")
      if (m < n) {
        stop("Linear Function - Rank 1: m must be >= n")
      }
      sum_jx <- rank_one_sum(1:n, par)
      fi <- 1:m * sum_jx - 1
      sum(fi * fi)
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Linear Function - Rank 1")
      if (m < n) {
        stop("Linear Function - Rank 1: m must be >= n")
      }
      sum_jx <- rank_one_sum(1:n, par)
      fi <- 1:m * sum_jx - 1
      2 * 1:n * sum(1:m * fi)
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Linear Function - Rank 1")
      if (m < n) {
        stop("Linear Function - Rank 1: m must be >= n")
      }
      h <- matrix(0.0, nrow = n, ncol = n)
      s1 <- 0.0
      for (i in 1:m) {
        s1 <- s1 + i^2
      }
      s1 <- 2.0 * s1

      for (j in 1:n) {
        for (i in 1:j) {
          h[i, j] <- i * j * s1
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
      n <- validate_dimension(length(par), "Linear Function - Rank 1")
      if (m < n) {
        stop("Linear Function - Rank 1: m must be >= n")
      }
      sum_jx <- rank_one_sum(1:n, par)
      fi <- 1:m * sum_jx - 1
      fsum <- sum(fi * fi)
      grad <- 2 * 1:n * sum(1:m * fi)
      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 45) {
      n <- validate_dimension(n, "Linear Function - Rank 1")
      if (m < n) {
        stop("Linear Function - Rank 1: m must be >= n")
      }
      rep(1, n)
    },
    # One solution of the weighted sum constraint at n = 5, m = 100.
    fmin = 100 * 99 / (2 * 201),
    xmin = c(3 / 201, 0, 0, 0, 0),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      n <- validate_dimension(length(par), "Linear Function - Rank 1")
      if (m < n) {
        stop("Linear Function - Rank 1: m must be >= n")
      }
      j <- seq_len(n)
      # Twice the sum of squares from 1 to m.
      scale <- m * (m + 1) * (2 * m + 1) / 3
      scale * rank_one_sum(j, v) * j
    }
  )
}

# Near a minimum, large terms can cancel. Split before multiplying since
# even an accurate sum cannot recover bits lost when forming j * x.
# With j >= 1, the offset dominates each x and every weighted partial sum.
# Adding it and subtracting it rounds x to a common scale, leaving room
# for the integer weights. Accumulate the discarded bits separately.
rank_one_sum <- function(j, x) {
  offset <- 4 * sum(j * abs(x))
  # Fall back if adding the offset could overflow.
  if (!is.finite(2 * offset)) {
    return(sum(j * x))
  }
  high <- (offset + x) - offset
  sum(j * high) + sum(j * (x - high))
}
