#' Extended Rosenbrock Function
#'
#' Test function 21 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable but even, number
#'   of summand functions `m = n`.
#' - Minima: `f = 0` at `rep(1, n)` for every valid `n`. The returned
#'   `fmin` is this dimension-independent value, while the returned `xmin`
#'   is the `n = 8` example.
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
#' Spedicato, E. (1975).
#' *Computational experience with quasi-Newton algorithms for minimization
#' problems of moderately large size* (Report CISE-N-175).
#' Segrate, Milano: Computing Center, CISE.
#' @examples
#' exros <- ex_rosen()
#' # 6 variable problem using the standard starting point
#' x0_6 <- exros$x0(6)
#' res_6 <- stats::optim(x0_6, exros$fn, exros$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(exros$x0(8), exros$fn, exros$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), exros$fn, exros$gr,
#'                       method = "L-BFGS-B")
#' @export
ex_rosen <- function() {
  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Extended Rosenbrock",
        min = 2L,
        multiple = 2L
      )
      fsum <- 0
      for (i in 1:(n / 2)) {
        p2 <- 2 * i
        p1 <- p2 - 1
        f_p1 <- 10 * (par[p2] - par[p1]^2)
        f_p2 <- 1 - par[p1]
        fsum <- fsum + f_p1 * f_p1 + f_p2 * f_p2
      }

      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Extended Rosenbrock",
        min = 2L,
        multiple = 2L
      )
      grad <- rep(0, n)
      for (i in 1:(n / 2)) {
        p2 <- 2 * i
        p1 <- p2 - 1
        xx <- par[p1] * par[p1]
        yx <- par[p2] - xx
        f_p1 <- 10 * yx
        f_p2 <- 1 - par[p1]

        grad[p1] <- grad[p1] - 400 * par[p1] * yx - 2 * f_p2
        grad[p2] <- grad[p2] + 200 * yx
      }
      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(
        length(x),
        "Extended Rosenbrock",
        min = 2L,
        multiple = 2L
      )
      h <- matrix(0.0, nrow = n, ncol = n)
      halfn <- n / 2
      for (jh in 1:halfn) {
        j <- 2 * jh - 1 # issue because Fortran used do j = 1, n, 2
        h[j, j] <- 1.2e+3 * x[j]^2 - 4.0e+2 * x[j + 1] + 2.0
        h[j, j + 1] <- -4.0e+2 * x[j]
        h[j + 1, j + 1] <- 2.0e+2
      }
      for (j in 1:(n - 1)) {
        # symmetrize
        for (k in (j + 1):n) {
          h[k, j] <- h[j, k]
        }
      }
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Extended Rosenbrock",
        min = 2L,
        multiple = 2L
      )

      fsum <- 0
      grad <- rep(0, n)
      for (i in 1:(n / 2)) {
        p2 <- 2 * i
        p1 <- p2 - 1
        xx <- par[p1] * par[p1]

        yx <- par[p2] - xx
        f_p1 <- 10 * yx
        f_p2 <- 1 - par[p1]

        fsum <- fsum + f_p1 * f_p1 + f_p2 * f_p2

        grad[p1] <- grad[p1] - 400 * par[p1] * yx - 2 * f_p2
        grad[p2] <- grad[p2] + 200 * yx
      }
      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 8) {
      n <- validate_dimension(n, "Extended Rosenbrock", min = 2L, multiple = 2L)
      rep(c(-1.2, 1), n / 2)
    },
    fmin = 0,
    xmin = rep(1, 8), # n=8 example
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Extended Rosenbrock",
        min = 2L,
        multiple = 2L
      )
      i <- seq.int(1, n, by = 2)
      j <- i + 1
      out <- numeric(n)
      cross <- -400 * par[i]
      out[i] <- (1200 * par[i]^2 - 400 * par[j] + 2) * v[i] + cross * v[j]
      out[j] <- cross * v[i] + 200 * v[j]
      out
    }
  )
}
