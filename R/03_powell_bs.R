#' Powell Badly Scaled Function
#'
#' Test function 3 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n = 2`, number of summand
#'   functions `m = 2`.
#' - Minima: `f = 0` at approximately `(1.09816e-5, 9.10615)` and
#'   at the point obtained by swapping the coordinates.
#'
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Powell, M. J. D. (1970).
#' A hybrid method for nonlinear equations.
#' In P. Rabinowitz (Ed.),
#' *Numerical Methods for Nonlinear Algebraic Equations* (pp87-114).
#' New York: Gordon & Breach.
#'
#' @examples
#' fun <- powell_bs()
#' # Optimize using the standard starting point
#' x0 <- fun$x0
#' res_x0 <- stats::optim(par = x0, fn = fun$fn, gr = fun$gr, method =
#' "L-BFGS-B")
#' # Use your own starting point
#' res <- stats::optim(c(0.1, 0.2), fun$fn, fun$gr, method = "L-BFGS-B")
#' @export
powell_bs <- function() {
  fixed_problem(
    m = NA,
    fn = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Powell Badly Scaled",
        min = 2L,
        max = 2L
      )
      x <- par[1]
      y <- par[2]

      f1 <- 1e4 * x * y - 1
      f2 <- exp(-x) + exp(-y) - 1.0001

      f1 * f1 + f2 * f2
    },
    gr = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Powell Badly Scaled",
        min = 2L,
        max = 2L
      )
      x <- par[1]
      y <- par[2]
      a <- 2e4 * (1e4 * x * y - 1)
      b <- 2 * (exp(-x) + exp(-y) - 1.0001)

      stats::setNames(
        c(
          y * a - exp(-x) * b,
          x * a - exp(-y) * b
        ),
        names(par)
      )
    },
    he = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Powell Badly Scaled",
        min = 2L,
        max = 2L
      )
      x1 <- par[1]
      x2 <- par[2]
      h <- matrix(NA, nrow = 2, ncol = 2)
      t1 <- 1.0e+04 * x1 * x2 - 1
      t2 <- exp(-x1) + exp(-x2) - 1.0001
      h[1, 1] <- 2.0 * (1.0e+8 * x2^2 + t2 * exp(-x1) + exp(-x1)^2)
      h[1, 2] <- 2.0 * (t1 * 1.0e+04 + 1.0e+8 * x1 * x2 + exp(-x1 - x2))
      h[2, 2] <- 2.0 * (1.0e+8 * x1^2 + t2 * exp(-x2) + exp(-x2)^2)
      h[2, 1] <- h[1, 2]
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Powell Badly Scaled",
        min = 2L,
        max = 2L
      )
      x <- par[1]
      y <- par[2]

      f1 <- 1e4 * x * y - 1
      f2 <- exp(-x) + exp(-y) - 1.0001

      a <- 2e4 * f1
      b <- 2 * f2

      list(
        fn = f1 * f1 + f2 * f2,
        gr = stats::setNames(
          c(
            y * a - exp(-x) * b,
            x * a - exp(-y) * b
          ),
          names(par)
        )
      )
    },
    x0 = c(0, 1),
    fmin = 0,
    xmin = c(1.0981593296998175e-5, 9.106146739866524)
  )
}
