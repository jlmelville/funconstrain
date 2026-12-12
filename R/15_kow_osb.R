#' Kowalik and Osborne Function
#'
#' Test function 15 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n = 4`, number of summand
#'   functions `m = 11`.
#' - Minima: `f = 3.07505...e-4`;
#'   and `f = 1.02734...e-3` at `(Inf, -14.07..., -Inf, -Inf)`.
#' @note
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
#' Kowalik, J. S., & Osborne, M. R. (1968).
#' *Methods for unconstrained optimization problems.*
#' New York, NY: Elsevier North-Holland.
#'
#' @examples
#' fun <- kow_osb()
#' # Optimize using the standard starting point
#' x0 <- fun$x0
#' res_x0 <- stats::optim(par = x0, fn = fun$fn, gr = fun$gr, method =
#' "L-BFGS-B")
#' # Use your own starting point
#' res <- stats::optim(c(0.1, 0.2, 0.3, 0.4), fun$fn, fun$gr, method =
#' "L-BFGS-B")
#' @export
kow_osb <- function() {
  m <- 11
  y <- c(
    0.1957,
    0.1947,
    0.1735,
    0.1600,
    0.0844,
    0.0627,
    0.0456,
    0.0342,
    0.0323,
    0.0235,
    0.0246
  )
  u <- c(4, 2, 1, 0.5, 0.25, 0.167, 0.125, 0.1, 0.0833, 0.0714, 0.0625)
  fixed_problem(
    fn = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Kowalik-Osborne",
        min = 4L,
        max = 4L
      )
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]
      x4 <- par[4]

      fsum <- 0
      for (i in 1:m) {
        ui2 <- u[i] * u[i]
        num <- (ui2 + u[i] * x2)
        den <- (ui2 + u[i] * x3 + x4)
        fi <- y[i] - (x1 * num) / den
        fsum <- fsum + fi * fi
      }
      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Kowalik-Osborne",
        min = 4L,
        max = 4L
      )
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]
      x4 <- par[4]

      grad <- c(0, 0, 0, 0)
      for (i in 1:m) {
        ui2 <- u[i] * u[i]
        num <- ui2 + u[i] * x2
        den <- (ui2 + u[i] * x3 + x4)
        den2 <- den * den
        fi <- y[i] - (x1 * num) / den

        f2 <- 2 * fi
        nf2 <- f2 * num
        nfx2 <- nf2 * x1

        grad[1] <- grad[1] - nf2 / den
        grad[2] <- grad[2] - (f2 * u[i] * x1) / den
        grad[3] <- grad[3] + (nfx2 * u[i]) / den2
        grad[4] <- grad[4] + nfx2 / den2
      }
      grad
    },
    he = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Kowalik-Osborne",
        min = 4L,
        max = 4L
      )
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]
      x4 <- par[4]
      h <- matrix(0.0, ncol = 4, nrow = 4)
      for (i in 1:m) {
        s1 <- u[i] + x2
        t1 <- u[i]^2 + u[i] * x3 + x4

        if (t1 != 0.0) {
          d1 <- y[i] - x1 * u[i] * s1 / t1
          h[1, 1] <- h[1, 1] + 2.0 * (u[i] * s1 / t1)^2
          h[1, 2] <- h[1, 2] + 2.0 * u[i] / t1 * (x1 * u[i] * s1 / t1 - d1)
          h[2, 2] <- h[2, 2] + 2.0 * (x1 * u[i] / t1)^2
          h[1, 3] <- h[1, 3] +
            2.0 * s1 * u[i]^2 / t1^2 * (d1 - u[i] * s1 * x1 / t1)
          h[2, 3] <- h[2, 3] +
            2.0 * x1 * u[i]^2 / t1^2 * (d1 - x1 * u[i] * s1 / t1)
          h[3, 3] <- h[3, 3] +
            2.0 * u[i]^3 * x1 * s1 / t1^3 * (x1 * u[i] * s1 / t1 - 2.0 * d1)
          h[1, 4] <- h[1, 4] +
            2.0 * u[i] * s1 / t1^2 * (d1 - u[i] * s1 * x1 / t1)
          h[2, 4] <- h[2, 4] +
            2.0 * x1 * u[i] / t1^2 * (d1 - x1 * u[i] * s1 / t1)
          h[3, 4] <- h[3, 4] +
            2.0 * x1 * u[i]^2 * s1 / t1^3 * (x1 * u[i] * s1 / t1 - 2.0 * d1)
          h[4, 4] <- h[4, 4] +
            2.0 * x1 * u[i] * s1 / t1^3 * (x1 * u[i] * s1 / t1 - 2.0 * d1)
        } else {
          stop("Hessian is undefined at this parameter value")
        }
      }
      h[2, 1] <- h[1, 2]
      h[3, 1] <- h[1, 3]
      h[3, 2] <- h[2, 3]
      h[4, 1] <- h[1, 4]
      h[4, 2] <- h[2, 4]
      h[4, 3] <- h[3, 4]
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      validate_dimension(
        length(par),
        "Kowalik-Osborne",
        min = 4L,
        max = 4L
      )
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]
      x4 <- par[4]

      fsum <- 0
      grad <- c(0, 0, 0, 0)
      for (i in 1:m) {
        ui2 <- u[i] * u[i]
        num <- ui2 + u[i] * x2
        den <- (ui2 + u[i] * x3 + x4)
        den2 <- den * den
        fi <- y[i] - (x1 * num) / den
        f2 <- 2 * fi
        nf2 <- f2 * num
        nfx2 <- nf2 * x1

        fsum <- fsum + fi * fi

        grad[1] <- grad[1] - nf2 / den
        grad[2] <- grad[2] - (f2 * u[i] * x1) / den
        grad[3] <- grad[3] + (nfx2 * u[i]) / den2
        grad[4] <- grad[4] + nfx2 / den2
      }
      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = c(0.25, 0.39, 0.415, 0.39),
    fmin = 3.07505e-4,
    xmin = c(0.1928069, 0.1912823, 0.1230565, 0.1360623) # ??? MAY BE OTHERS
  )
}
