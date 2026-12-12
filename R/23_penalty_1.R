#' Penalty Function I
#'
#' Test function 23 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of summand
#'   functions `m = n + 1`.
#' - Minima: `f = 2.24997...e-5` if `n = 4`;
#'   `f = 7.08765...e-5` if `n = 10`. The returned `fmin` and `xmin`
#'   describe the `n = 4` example.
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
#' Gill, P. E., Murray, W., & Pitfield, R. A. (1972).
#' *The implementation of two revised quasi-Newton algorithms for
#' unconstrained optimization* (Report NAC-11).
#' Teddington, London: National Physical Laboratory, Division of Numerical
#' Analysis and Computing.
#' @examples
#' pen1 <- penalty_1()
#' # 6 variable problem using the standard starting point
#' x0_6 <- pen1$x0(6)
#' res_6 <- stats::optim(x0_6, pen1$fn, pen1$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(pen1$x0(8), pen1$fn, pen1$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), pen1$fn, pen1$gr,
#'                       method = "L-BFGS-B")
#' @export
penalty_1 <- function() {
  a <- 1e-5
  sqrta <- sqrt(a)
  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Penalty Function I")
      fsum <- 0
      fn1 <- 0
      for (i in 1:n) {
        fi <- sqrta * (par[i] - 1)
        fsum <- fsum + fi * fi
        fn1 <- fn1 + par[i] * par[i]
      }

      fn1 <- fn1 - 0.25
      fsum <- fsum + fn1 * fn1
      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Penalty Function I")
      grad <- rep(0, n)
      fn1 <- 0

      for (i in 1:n) {
        fi <- sqrta * (par[i] - 1)
        grad[i] <- grad[i] + 2 * sqrta * fi
        fn1 <- fn1 + par[i] * par[i]
      }
      fn1 <- fn1 - 0.25
      grad <- grad + 4 * par * fn1
      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Penalty Function I")
      h <- matrix(0.0, nrow = n, ncol = n)
      t1 <- -0.25
      for (j in 1:n) {
        t1 <- t1 + x[j]^2
      }
      d1 <- 2.0e-5
      th <- 4.0 * t1
      for (j in 1:n) {
        if (j > 1) {
          for (k in 1:(j - 1)) {
            h[k, j] <- 8.0 * x[j] * x[k]
          }
        }
        h[j, j] <- d1 + th + 8.0 * x[j]^2
        ## ! h[j,j) <- th + 8.0*x(j) ^ 2 - 1.0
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
      n <- validate_dimension(length(par), "Penalty Function I")

      fn1 <- 0
      grad <- rep(0, n)
      fsum <- 0
      for (i in 1:n) {
        fi <- sqrta * (par[i] - 1)
        fsum <- fsum + fi * fi
        grad[i] <- grad[i] + 2 * sqrta * fi
        fn1 <- fn1 + par[i] * par[i]
      }
      fn1 <- fn1 - 0.25
      fsum <- fsum + fn1 * fn1
      grad <- grad + 4 * par * fn1

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 25) {
      n <- validate_dimension(n, "Penalty Function I")
      1:n
    },
    fmin = 2.24997e-5,
    xmin = c(0.2500075, 0.2500075, 0.2500075, 0.2500075), # n=4 case
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      validate_dimension(length(par), "Penalty Function I")
      (2 * a + 4 * (sum(par^2) - 0.25)) * v + 8 * sum(par * v) * par
    }
  )
}
