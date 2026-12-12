#' Extended Powell Function
#'
#' Test function 22 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable but a multiple of
#'   4, number of summand functions `m = n`.
#' - Minima: `f = 0` at `rep(0, n)` for every valid `n`. The returned
#'   `fmin` is this dimension-independent value, while the returned `xmin`
#'   is the `n = 4` example.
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
#' expow <- ex_powell()
#' # 12 variable problem using the standard starting point
#' x0_12 <- expow$x0(12)
#' res_12 <- stats::optim(x0_12, expow$fn, expow$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(expow$x0(8), expow$fn, expow$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), expow$fn, expow$gr,
#'                       method = "L-BFGS-B")
#' @export
ex_powell <- function() {
  sqrt10 <- sqrt(10)
  sqrt5 <- sqrt(5)

  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Extended Powell",
        min = 4L,
        multiple = 4L
      )
      fsum <- 0
      for (i in 1:(n / 4)) {
        w <- 4 * i - 3
        x <- 4 * i - 2
        y <- 4 * i - 1
        z <- 4 * i

        fw <- par[w] + 10 * par[x]
        fxs <- 5 * (par[y] - par[z])^2
        fy <- (par[x] - 2 * par[y])^2
        fzs <- 10 * (par[w] - par[z])^4

        fsum <- fsum + fw * fw + fxs + fy * fy + fzs
      }

      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Extended Powell",
        min = 4L,
        multiple = 4L
      )
      grad <- rep(0, n)

      for (i in 1:(n / 4)) {
        w <- 4 * i - 3
        x <- 4 * i - 2
        y <- 4 * i - 1
        z <- 4 * i

        fw <- par[w] + 10 * par[x]
        pyz <- par[y] - par[z]
        px2py <- par[x] - 2 * par[y]
        px2py2 <- px2py * px2py
        px2py3 <- px2py2 * px2py
        pwz <- par[w] - par[z]
        pwz2 <- pwz * pwz
        pwz3 <- pwz2 * pwz

        grad[w] <- grad[w] + 40 * pwz3 + 2 * fw
        grad[x] <- grad[x] + 4 * px2py3 + 20 * fw
        grad[y] <- grad[y] + 10 * pyz - 8 * px2py3
        grad[z] <- grad[z] - 10 * pyz - 40 * pwz3
      }
      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(
        length(x),
        "Extended Powell",
        min = 4L,
        multiple = 4L
      )
      h <- matrix(0.0, nrow = n, ncol = n)
      qn <- n / 4
      for (j4 in 1:qn) {
        j <- 4 * j4 - 3
        t2 <- x[j + 1] - 2.0 * x[j + 2]
        t3 <- x[j] - x[j + 3]
        s1 <- 12.0 * t2^2
        s2 <- 120.0 * t3^2

        h[j, j] <- 2.0 + s2
        h[j, j + 1] <- 2.0 * 10.0
        h[j + 1, j + 1] <- 2.0e+2 + s1

        h[j, j + 2] <- 0.0
        h[j + 1, j + 2] <- -2.0 * s1
        h[j + 2, j + 2] <- 10.0 + 4.0 * s1

        h[j, j + 3] <- -s2
        h[j + 1, j + 3] <- 0.0
        h[j + 2, j + 3] <- -10.0
        h[j + 3, j + 3] <- 10.0 + s2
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
        "Extended Powell",
        min = 4L,
        multiple = 4L
      )

      fsum <- 0
      grad <- rep(0, n)
      for (i in 1:(n / 4)) {
        w <- 4 * i - 3
        x <- 4 * i - 2
        y <- 4 * i - 1
        z <- 4 * i

        fw <- par[w] + 10 * par[x]
        pyz <- par[y] - par[z]
        fxs <- 5 * pyz * pyz
        px2py <- par[x] - 2 * par[y]
        fy <- px2py * px2py
        px2py3 <- fy * px2py
        pwz <- par[w] - par[z]
        pwz2 <- pwz * pwz
        pwz3 <- pwz2 * pwz
        fzs <- 10 * pwz2 * pwz2

        fsum <- fsum + fw * fw + fxs + fy * fy + fzs

        grad[w] <- grad[w] + 40 * pwz3 + 2 * fw
        grad[x] <- grad[x] + 4 * px2py3 + 20 * fw
        grad[y] <- grad[y] + 10 * pyz - 8 * px2py3
        grad[z] <- grad[z] - 10 * pyz - 40 * pwz3
      }
      grad

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 20) {
      n <- validate_dimension(n, "Extended Powell", min = 4L, multiple = 4L)
      rep(c(3, -1, 0, 1), n / 4)
    },
    fmin = 0,
    xmin = rep(0, 4), # n=4 example
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(
        length(par),
        "Extended Powell",
        min = 4L,
        multiple = 4L
      )
      w <- seq.int(1, n, by = 4)
      x <- w + 1
      y <- w + 2
      z <- w + 3
      wx <- 2 * (v[w] + 10 * v[x])
      yz <- 10 * (v[y] - v[z])
      xy <- 12 * (par[x] - 2 * par[y])^2 * (v[x] - 2 * v[y])
      wz <- 120 * (par[w] - par[z])^2 * (v[w] - v[z])
      out <- numeric(n)
      out[w] <- wx + wz
      out[x] <- 10 * wx + xy
      out[y] <- yz - 2 * xy
      out[z] <- -yz - wz
      out
    }
  )
}
