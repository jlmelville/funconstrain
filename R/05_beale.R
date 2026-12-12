#' Beale Function
#'
#' Test function 5 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n = 2`, number of summand
#'   functions `m = 3`.
#' - Minima: `f = 0` at `(3, 0.5) `,
#'
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Beale, E. M. L. (1958).
#' *On an iterative method for finding a local minimum of a function of more
#' than one variable* (No. 25).
#' Statistical Techniques Research Group, Section of Mathematical Statistics,
#' Department of Mathematics, Princeton University.
#'
#' @examples
#' fun <- beale()
#' # Optimize using the standard starting point
#' x0 <- fun$x0
#' res_x0 <- stats::optim(par = x0, fn = fun$fn, gr = fun$gr, method =
#' "L-BFGS-B")
#' # Use your own starting point
#' res <- stats::optim(c(0.1, 0.2), fun$fn, fun$gr, method = "L-BFGS-B")
#' @export
beale <- function() {
  fixed_problem(
    m = NA,
    fn = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Beale", min = 2L, max = 2L)
      x <- par[1]
      y <- par[2]
      yy <- y * y
      yyy <- yy * y

      f1 <- 1.5 - x * (1 - y)
      f2 <- 2.25 - x * (1 - yy)
      f3 <- 2.625 - x * (1 - yyy)

      f1 * f1 + f2 * f2 + f3 * f3
    },
    gr = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Beale", min = 2L, max = 2L)
      x <- par[1]
      y <- par[2]

      yy <- y * y
      yyy <- yy * y

      f1 <- 1.5 - x * (1 - y)
      f2 <- 2.25 - x * (1 - yy)
      f3 <- 2.625 - x * (1 - yyy)

      stats::setNames(
        c(
          2 * (y - 1) * f1 + 2 * (yy - 1) * f2 + 2 * (yyy - 1) * f3,
          2 * x * f1 + 4 * x * y * f2 + 6 * x * yy * f3
        ),
        names(par)
      )
    },
    he = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Beale", min = 2L, max = 2L)
      x1 <- par[1]
      x2 <- par[2]
      h <- matrix(0.0, nrow = 2, ncol = 2)
      y5 <- c(1.5, 2.25, 2.625)
      for (i in 1:3) {
        # fixed m at 3
        t1 <- y5[i] - x1 * (1.0 - x2^i)
        h[1, 1] <- h[1, 1] + 2.0 * (x2^i - 1.0)^2
        h[1, 2] <- h[1, 2] +
          2.0 * (t1 * i * x2^(i - 1) + i * x1 * x2^(i - 1) * (x2^i - 1.0))
        # The linear residual has zero second derivative, including at x2 = 0.
        d2 <- if (i == 1) 0 else (i - 1) * i * x1 * x2^(i - 2)
        h[2, 2] <- h[2, 2] +
          2.0 * (t1 * d2 + (i * x1 * x2^(i - 1))^2)
        h[2, 1] <- h[1, 2]
      }
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Beale", min = 2L, max = 2L)
      x <- par[1]
      y <- par[2]
      yy <- y * y
      yyy <- yy * y

      f1 <- 1.5 - x * (1 - y)
      f2 <- 2.25 - x * (1 - yy)
      f3 <- 2.625 - x * (1 - yyy)

      list(
        fn = f1 * f1 + f2 * f2 + f3 * f3,
        gr = stats::setNames(
          c(
            2 * (y - 1) * f1 + 2 * (yy - 1) * f2 + 2 * (yyy - 1) * f3,
            2 * x * f1 + 4 * x * y * f2 + 6 * x * yy * f3
          ),
          names(par)
        )
      )
    },
    x0 = c(1, 1),
    fmin = 0,
    xmin = c(3, 0.5)
  )
}
