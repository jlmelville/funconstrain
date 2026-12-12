#' Variably Dimensioned Function
#'
#' Test function 25 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of summand
#'   functions `m = n + 2`.
#' - Minima: `f = 0` at `rep(1, n)` for every valid `n`. The returned
#'   `fmin` is this dimension-independent value, while the returned `xmin`
#'   is the `n = 6` example.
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
#' @examples
#' vdim <- var_dim()
#' # 6 variable problem using the standard starting point
#' x0_6 <- vdim$x0(6)
#' res_6 <- stats::optim(x0_6, vdim$fn, vdim$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(vdim$x0(8), vdim$fn, vdim$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), vdim$fn, vdim$gr,
#'                       method = "L-BFGS-B")
#' @export
var_dim <- function() {
  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Variably Dimensioned")
      fsum <- 0
      fn1 <- 0
      for (j in 1:n) {
        fj <- par[j] - 1
        fsum <- fsum + fj * fj
        fn1 <- fn1 + j * fj
      }
      fn1_fn1 <- fn1 * fn1
      # f_n+1 and f_n+2
      fsum <- fsum + fn1_fn1 + fn1_fn1 * fn1_fn1

      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Variably Dimensioned")

      fsum <- 0
      grad <- rep(0, n)
      fn1 <- 0
      for (j in 1:n) {
        fj <- par[j] - 1
        fn1 <- fn1 + j * fj
        grad[j] <- grad[j] + 2 * fj
      }

      fn1_2 <- fn1 * 2
      fn13_4 <- fn1_2 * fn1_2 * fn1
      grad <- grad + 1:n * (fn1_2 + fn13_4)

      grad
    },
    he = function(par) {
      par <- promote_integer(par)
      # quite big discrepancy in n, n from numeric approx.
      n <- validate_dimension(length(par), "Variably Dimensioned")
      h <- matrix(0.0, nrow = n, ncol = n)
      t1 <- 0.0
      for (j in 1:n) {
        t1 <- t1 + j * (par[j] - 1.0)
      }
      t <- 1.0 + 6.0 * t1^2 #
      for (j in 1:n) {
        h[j, j] <- 2.0 + 2.0 * t * j^2
        if (j > 1) {
          for (k in 1:(j - 1)) {
            h[k, j] <- 2.0 * t * j * k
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
      n <- validate_dimension(length(par), "Variably Dimensioned")

      fsum <- 0
      grad <- rep(0, n)
      fn1 <- 0
      for (j in 1:n) {
        fj <- par[j] - 1
        fn1 <- fn1 + j * fj
        fsum <- fsum + fj * fj
        grad[j] <- grad[j] + 2 * fj
      }

      fn1_fn1 <- fn1 * fn1
      # f_n+1 and f_n+2
      fsum <- fsum + fn1_fn1 + fn1_fn1 * fn1_fn1

      fn1_2 <- fn1 * 2
      fn13_4 <- fn1_fn1 * fn1_2 * 2
      grad <- grad + 1:n * (fn1_2 + fn13_4)

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 30) {
      n <- validate_dimension(n, "Variably Dimensioned")
      1 - (1:n) / n
    },
    fmin = 0,
    xmin = rep(1, 6), # n=6 example
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Variably Dimensioned")
      j <- seq_len(n)
      r <- sum(j * (par - 1))
      2 * v + (2 + 12 * r^2) * sum(j * v) * j
    }
  )
}
