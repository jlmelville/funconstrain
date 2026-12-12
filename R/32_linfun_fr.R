#' Linear Function - Full Rank
#'
#' Test function 32 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, `m >= n`.
#' - Minima: `f = m - n` at `rep(-1, n)` for every valid `n` and `m`. The
#'   returned `fmin = 96` and `xmin` describe the `m = 100, n = 4` example.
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
#' linfr <- linfun_fr(m = 10)
#' # 6 variable problem using the standard starting point
#' x0_6 <- linfr$x0(n = 6)
#' res_6 <- stats::optim(x0_6, linfr$fn, linfr$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(linfr$x0(8), linfr$fn, linfr$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), linfr$fn, linfr$gr,
#'                       method = "L-BFGS-B")
#'
#' # Use 20 summand functions
#' linfr_m20 <- linfun_fr(m = 20)
#' # Repeat 4 parameter optimization with new test function
#' res_n4_m20 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), linfr_m20$fn, linfr_m20$gr,
#' method = "L-BFGS-B")
#' @export
linfun_fr <- function(m = 100) {
  m <- validate_dimension(m, "Linear Function - Full Rank", label = "m")

  m2 <- 2 / m
  m4 <- 2 * m2

  list(
    m = m,
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Linear Function - Full Rank")
      if (m < n) {
        stop("Linear Function - Full Rank: m must be >= n")
      }
      sum_x <- sum(par)
      msx <- m2 * sum_x + 1
      fi <- par - msx
      fnm <- -msx

      sum(fi * fi) + (m - n) * fnm * fnm
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Linear Function - Full Rank")
      if (m < n) {
        stop("Linear Function - Full Rank: m must be >= n")
      }
      sum_x <- sum(par)
      msx <- m2 * sum_x + 1
      fi <- par - msx
      fnm <- -msx

      2 * fi - (m4 * (sum(fi) + (m - n) * fnm))
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Linear Function - Full Rank")
      if (m < n) {
        stop("Linear Function - Full Rank: m must be >= n")
      }
      h <- matrix(0.0, nrow = n, ncol = n)
      for (i in 1:n) {
        h[i, i] <- 2.0 # since quadratic
      }
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Linear Function - Full Rank")
      if (m < n) {
        stop("Linear Function - Full Rank: m must be >= n")
      }
      sum_x <- sum(par)
      msx <- m2 * sum_x + 1
      fi <- par - msx
      fnm <- -msx

      fsum <- sum(fi * fi) + (m - n) * fnm * fnm
      grad <- 2 * fi - (m4 * (sum(fi) + (m - n) * fnm))

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 45) {
      n <- validate_dimension(n, "Linear Function - Full Rank")
      if (m < n) {
        stop("Linear Function - Full Rank: m must be >= n")
      }
      rep(1, n)
    },
    fmin = 96, # m - n for example m=100, n=4
    xmin = rep(-1, 4), # need to get m and n. m=100, n=4 example
    hvp = function(par, v) {
      v <- product_direction(par, v)
      n <- validate_dimension(length(par), "Linear Function - Full Rank")
      if (m < n) {
        stop("Linear Function - Full Rank: m must be >= n")
      }
      2 * v
    }
  )
}
