#' Discrete Boundary Value Function
#'
#' Test function 28 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of summand
#'   functions `m = n`.
#' - Minima: `f = 0` for every valid `n`. The returned `fmin` is this
#'   dimension-independent value, while the returned `xmin` is the `n = 5`
#'   example.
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
#' dbv <- disc_bv()
#' # 6 variable problem using the standard starting point
#' x0_6 <- dbv$x0(6)
#' res_6 <- stats::optim(x0_6, dbv$fn, dbv$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(dbv$x0(8), dbv$fn, dbv$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), dbv$fn, dbv$gr,
#'                       method = "L-BFGS-B")
#' @export
disc_bv <- function() {
  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Discrete Boundary Value")
      h <- 1 / (n + 1)
      hsq <- h * h
      ti <- 1:n * h
      pt1 <- par + ti + 1

      fi <- 2 * par + hsq * 0.5 * pt1 * pt1 * pt1
      if (n > 1) {
        fi[1:(n - 1)] <- fi[1:(n - 1)] - par[2:n]
        fi[2:n] <- fi[2:n] - par[1:(n - 1)]
      }
      fsum <- sum(fi * fi)
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Discrete Boundary Value")
      grad <- rep(0, n)

      h <- 1 / (n + 1)
      hsq <- h * h
      ti <- 1:n * h
      pt1 <- par + ti + 1

      fi <- 2 * par + hsq * 0.5 * pt1 * pt1 * pt1
      if (n > 1) {
        fi[1:(n - 1)] <- fi[1:(n - 1)] - par[2:n]
        fi[2:n] <- fi[2:n] - par[1:(n - 1)]
      }

      grad <- 2 * fi * (1.5 * hsq * pt1 * pt1 + 2)
      if (n > 1) {
        grad[1:(n - 1)] <- grad[1:(n - 1)] - 2 * fi[2:n]
        grad[2:n] <- grad[2:n] - 2 * fi[1:(n - 1)]
      }
      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Discrete Boundary Value")
      h <- matrix(0.0, nrow = n, ncol = n)
      d1 <- 1.0 / (n + 1.0)
      if (n == 1) {
        arg <- x[1] + d1 + 1.0
        r <- 2.0 * x[1] + d1^2 * arg^3 / 2.0
        rp <- 2.0 + 1.5 * d1^2 * arg^2
        rpp <- 3.0 * d1^2 * arg
        h[1, 1] <- 2.0 * (rp^2 + r * rpp)
        return(h)
      }
      #       ! For i <- 1
      d2 <- d1
      arg <- x[1] + d2 + 1.0
      t <- 2.0 * x[1] - x[2] + d1^2 * arg^3 / 2.0
      t1 <- 2.0 + 1.5 * d1^2 * arg^2
      h[1, 1] <- 2.0 * (3.0 * d1^2 * arg * t + t1^2)
      h[1, 2] <- -2.0 * t1
      h[2, 2] <- 2.0

      if (n > 2) {
        for (i in 2:(n - 1)) {
          # ?? Check i is > 1 and n >=2
          d2 <- i * d1
          arg <- x[i] + d2 + 1.0
          t <- 2.0 * x[i] - x[i - 1] - x[i + 1] + d1^2 * arg^3 / 2.0
          t1 <- 2.0 + 1.5 * d1^2 * arg^2
          h[i - 1, i - 1] <- h[i - 1, i - 1] + 2.0
          h[i - 1, i] <- h[i - 1, i] - 2.0 * t1
          h[i, i] <- h[i, i] + 2.0 * (3.0 * d1^2 * arg * t + t1^2)
          h[i - 1, i + 1] <- h[i - 1, i + 1] + 2.0
          h[i, i + 1] <- h[i, i + 1] - 2.0 * t1
          h[i + 1, i + 1] <- h[i + 1, i + 1] + 2.0
        }
      }

      #       ! For i <- n
      d2 <- n * d1
      arg <- x[n] + d2 + 1.0
      t <- 2.0 * x[n] - x[n - 1] + d1^2 * arg^3 / 2.0
      t1 <- 2.0 + 1.5 * d1^2 * arg^2
      h[n - 1, n - 1] <- h[n - 1, n - 1] + 2.0
      h[n - 1, n] <- h[n - 1, n] - 2.0 * t1
      h[n, n] <- h[n, n] + 2.0 * (3.0 * d1^2 * arg * t + t1^2)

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
      n <- validate_dimension(length(par), "Discrete Boundary Value")

      h <- 1 / (n + 1)
      hsq <- h * h
      ti <- 1:n * h
      pt1 <- par + ti + 1

      fi <- 2 * par + hsq * 0.5 * pt1 * pt1 * pt1
      if (n > 1) {
        fi[1:(n - 1)] <- fi[1:(n - 1)] - par[2:n]
        fi[2:n] <- fi[2:n] - par[1:(n - 1)]
      }
      fsum <- sum(fi * fi)

      grad <- 2 * fi * (1.5 * hsq * pt1 * pt1 + 2)
      if (n > 1) {
        grad[1:(n - 1)] <- grad[1:(n - 1)] - 2 * fi[2:n]
        grad[2:n] <- grad[2:n] - 2 * fi[1:(n - 1)]
      }

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 35) {
      n <- validate_dimension(n, "Discrete Boundary Value")
      t <- seq_len(n) / (n + 1)
      t * (t - 1)
    },
    fmin = 0,
    xmin = c(-0.07502213, -0.1319762, -0.1648488, -0.1646647, -0.1174177), # n=5 case
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Discrete Boundary Value")
      h <- 1 / (n + 1)
      u <- par + seq_len(n) * h + 1
      neighbors <- function(x) c(0, x[-n]) + c(x[-1], 0)
      r <- 2 * par - neighbors(par) + 0.5 * h^2 * u^3
      d <- 2 + 1.5 * h^2 * u^2
      dr <- d * v - neighbors(v)
      2 * (d * dr - neighbors(dr) + 3 * h^2 * u * r * v)
    }
  )
}
