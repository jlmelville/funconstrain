#' Meyer Function
#'
#' Test function 10 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n = 3`, number of summand
#'   functions `m = 16`.
#' - Minima: the MGH (1981) only provides the optimal value, with
#'   `f = 87.9458...`. Meyer and Roth (1972) give the optimal parameter values as
#'   `(0.0056, 6181.4, 345.2)`, with `f = 88`.
#'
#' @note
#' The gradient vanishes at the exact solution. Rounding the coordinates can
#' make the first gradient component very large while barely changing the
#' objective. The stored solution uses additional digits. Check the gradient
#' at the point returned by your solver and allow for the parameter scales.
#'
#' The Hessian is undefined when a denominator in its formula is exactly zero,
#' so `he()` raises an error at that parameter value.
#'
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Meyer, R. R. (1970).
#' Theoretical and computational aspects of nonlinear regression.
#' In J. B. Rosen, O. L. Mangasarian, and K. Ritter (Eds.)
#' *Nonlinear programming* (pp465-496).
#' New York: Academic Press.
#'
#' Meyer, R. R., & Roth, P. M. (1972).
#' Modified damped least squares: an algorithm for non-linear estimation.
#' *IMA Journal of Applied Mathematics*, *9*(2), 218-233.
#' <https://doi.org/10.1093/imamat/9.2.218>
#'
#' @examples
#' fun <- meyer()
#' # Optimize using the standard starting point
#' x0 <- fun$x0
#' res_x0 <- stats::optim(par = x0, fn = fun$fn, gr = fun$gr, method =
#' "L-BFGS-B")
#' # Use your own starting point
#' res <- stats::optim(c(0.1, 0.2, 0.3), fun$fn, fun$gr, method = "L-BFGS-B")
#' @export
meyer <- function() {
  y <- c(
    34780,
    28610,
    23650,
    19630,
    16370,
    13720,
    11540,
    9744,
    8261,
    7030,
    6005,
    5147,
    4427,
    3820,
    3307,
    2872
  )
  m <- 16
  fixed_problem(
    fn = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Meyer", min = 3L, max = 3L)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]

      ti <- 45 + 5 * (1:m)
      fi <- x1 * exp(x2 / (ti + x3)) - y

      sum(fi * fi)
    },
    gr = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Meyer", min = 3L, max = 3L)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]

      ti <- 45 + 5 * (1:m)
      tix3 <- ti + x3
      tix3s <- tix3 * tix3
      e <- exp(x2 / tix3)
      fi <- x1 * e - y
      ef2 <- e * fi * 2

      dx <- sum(ef2)
      dy <- sum((x1 * ef2) / tix3)
      dz <- -sum((x1 * x2 * ef2) / tix3s)
      c(dx, dy, dz)
    },
    he = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Meyer", min = 3L, max = 3L)
      #      y10 <- c(34780.0, 28610.0, 23650.0, 19630.0, 16370.0, 13720.0, 11540.0, 9744.0,
      #           8261.0, 7030.0, 6005.0, 5147.0, 4427.0, 3820.0, 3307.0, 2872.0)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]
      h <- matrix(0.0, ncol = 3, nrow = 3)
      for (i in 1:m) {
        d1 <- 4.5e+01 + 5.0 * i
        d2 <- d1 + x3
        if (d2 != 0.0) {
          t1 <- exp(x2 / d2)
          t2 <- x1 * t1 - y[i]
          s1 <- t2 + t1 * x1
          h[1, 1] <- h[1, 1] + 2.0 * t1^2
          h[1, 2] <- h[1, 2] + 2.0 * s1 * t1 / d2
          h[2, 2] <- h[2, 2] + 2.0 * t1 * s1 * x1 / d2^2
          h[1, 3] <- h[1, 3] - 2.0 * t1 * s1 * x2 / d2^2
          h[2, 3] <- h[2, 3] - 2.0 * t1 * x1 / d2^2 * (t2 + s1 * x2 / d2)
          h[3, 3] <- h[3, 3] +
            2.0 * t1 * x1 * x2 / d2^3 * (2.0 * t2 + s1 * x2 / d2)
        } else {
          stop("Hessian is undefined at this parameter value")
        }
      } # end loop
      h[2, 1] <- h[1, 2]
      h[3, 1] <- h[1, 3]
      h[3, 2] <- h[2, 3]
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Meyer", min = 3L, max = 3L)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]

      ti <- 45 + 5 * (1:m)
      tix3 <- ti + x3
      tix3s <- tix3 * tix3
      e <- exp(x2 / tix3)
      fi <- x1 * e - y
      fsum <- sum(fi * fi)

      ef2 <- e * fi * 2

      dx <- sum(ef2)
      dy <- sum((x1 * ef2) / tix3)
      dz <- -sum((x1 * x2 * ef2) / tix3s)
      grad <- c(dx, dy, dz)

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = c(0.02, 4000, 250),
    fmin = 87.94585517085112,
    xmin = c(0.005609636471028053, 6181.346346286372, 345.2236346241365)
  )
}
