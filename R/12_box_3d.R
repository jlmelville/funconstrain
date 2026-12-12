#' Box Three-Dimensional Function
#'
#' Test function 12 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n = 3`, number of summand
#'   functions `m >= n`.
#' - Minima: `f = 0` at `(1, 10, 1), (10, 1, -1)` and
#'     where `x1 = x2` and `x3 = 0`, for every valid `m`. The returned
#'     `fmin` is applicable to all valid `m`; `xmin` is `NA` because no
#'     single location is selected or stored for these multiple minima.
#'
#' @param m Number of summand functions in the objective function. Should be
#'   equal to or greater than 3.
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Box, M. J. (1966).
#' A comparison of several current optimization methods, and the use of
#' transformations in constrained problems.
#' *The Computer Journal*, *9*(1), 67-77.
#' <https://doi.org/10.1093/comjnl/9.1.67>
#'
#' @examples
#' # Use 10 summand functions
#' fun <- box_3d(m = 10)
#' # Optimize using the standard starting point
#' x0 <- fun$x0
#' res_x0 <- stats::optim(par = x0, fn = fun$fn, gr = fun$gr, method =
#' "L-BFGS-B")
#' # Use your own starting point
#' res <- stats::optim(c(0.1, 0.2, 0.3), fun$fn, fun$gr, method = "L-BFGS-B")
#'
#' # Use 20 summand functions
#' fun20 <- box_3d(m = 20)
#' res <- stats::optim(fun20$x0, fun20$fn, fun20$gr, method = "L-BFGS-B")
#' @export
box_3d <- function(m = 20) {
  m <- validate_dimension(m, "Box 3D", min = 3L, label = "m")
  fixed_problem(
    fn = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Box 3D", min = 3L, max = 3L)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]

      fsum <- 0
      for (i in 1:m) {
        ti <- 0.1 * i
        fi <- exp(-ti * x1) - exp(-ti * x2) - x3 * (exp(-ti) - exp(-i))
        fsum <- fsum + fi * fi
      }
      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Box 3D", min = 3L, max = 3L)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]

      grad <- c(0, 0, 0)
      for (i in 1:m) {
        ti <- 0.1 * i
        etx1 <- exp(-ti * x1)
        etx2 <- exp(-ti * x2)
        et <- exp(-ti)
        fi <- etx1 - etx2 - x3 * (et - exp(-i))
        fi2 <- fi * 2
        grad[1] <- grad[1] - fi2 * ti * etx1
        grad[2] <- grad[2] + fi2 * ti * etx2
        grad[3] <- grad[3] - fi2 * (et - exp(-10 * ti))
      }
      grad
    },
    he = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Box 3D", min = 3L, max = 3L)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]
      h <- matrix(0.0, ncol = 3, nrow = 3)

      for (i in 1:m) {
        d1 <- 0.1 * i
        t1 <- exp(-d1 * x1)
        t2 <- exp(-d1 * x2)
        t3 <- exp(-10.0 * d1)
        t4 <- exp(-d1)
        s1 <- t1 - t2 - x3 * (t4 - t3)
        h[1, 1] <- h[1, 1] + 2.0 * t1 * d1^2 * (s1 + t1)
        h[1, 2] <- h[1, 2] - 2.0 * t1 * t2 * d1^2
        h[2, 2] <- h[2, 2] + 2.0 * t2 * d1^2 * (t2 - s1)
        h[1, 3] <- h[1, 3] - 2.0 * d1 * t1 * (t3 - t4)
        h[2, 3] <- h[2, 3] + 2.0 * d1 * t2 * (t3 - t4)
        h[3, 3] <- h[3, 3] + 2.0 * (t3 - t4)^2
      }
      h[2, 1] <- h[1, 2]
      h[3, 1] <- h[1, 3]
      h[3, 2] <- h[2, 3]
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      validate_dimension(length(par), "Box 3D", min = 3L, max = 3L)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]

      fsum <- 0
      grad <- c(0, 0, 0)
      for (i in 1:m) {
        ti <- 0.1 * i
        etx1 <- exp(-ti * x1)
        etx2 <- exp(-ti * x2)
        et <- exp(-ti)
        fi <- etx1 - etx2 - x3 * (et - exp(-i))

        fsum <- fsum + fi * fi

        fi2 <- fi * 2
        grad[1] <- grad[1] - fi2 * ti * etx1
        grad[2] <- grad[2] + fi2 * ti * etx2
        grad[3] <- grad[3] - fi2 * (et - exp(-10 * ti))
      }
      grad

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = c(0, 10, 20),
    fmin = 0,
    xmin = rep(NA, 3) # See documentation for multiple minima points.
  )
}
