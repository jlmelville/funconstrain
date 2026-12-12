#' Chebyquad Function
#'
#' Test function 35 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of
#'   summand functions `m >= n`.
#' - Minima: `f = 0` for `m = n`, `1 <= n <= 7` and `n = 9`;
#'   `f = 3.51687...e-3` for `m = n = 8`;
#'   `f = 6.50395...e-3` for `m = n = 10`. The returned `fmin` and `xmin`
#'   describe the `n = m = 8` example.
#'
#' The number of parameters, `n`, in the objective function is not
#' specified when invoking this function. It is implicitly set by the length of
#' the parameter vector passed to the objective and gradient functions that this
#' function creates. See the 'Examples' section.
#'
#' @param m Number of summand functions in the objective function. `NULL` uses
#'   `m = n`; otherwise, `m` must be equal to or greater than `n`.
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Fletcher, R. (1965).
#' Function minimization without evaluating derivatives - a review.
#' *The Computer Journal*, *8*(1), 33-41.
#' <https://doi.org/10.1093/comjnl/8.1.33>
#'
#' @examples
#' cheb <- chebyquad()
#' # 6 variable problem using the standard starting point
#' x0_6 <- cheb$x0(n = 6)
#' res_6 <- stats::optim(x0_6, cheb$fn, cheb$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(cheb$x0(8), cheb$fn, cheb$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), cheb$fn, cheb$gr, method =
#' "L-BFGS-B")
#'
#' # Use 7 summand functions with 4 parameters
#' cheb_m7 <- chebyquad(m = 7)
#' res_n4_m7 <- stats::optim(
#'   cheb_m7$x0(4), cheb_m7$fn, cheb_m7$gr, method = "L-BFGS-B"
#' )
#' @export
chebyquad <- function(m = NULL) {
  if (!is.null(m)) {
    m <- validate_dimension(m, "Chebyquad", label = "m")
  }

  effective_m <- function(n) {
    if (is.null(m)) {
      return(n)
    }
    if (m < n) {
      stop("Chebyquad: m must be >= n")
    }
    m
  }

  curvature_at <- function(x, v = NULL) {
    x <- promote_integer(x)
    n <- validate_dimension(length(x), "Chebyquad")
    current_m <- effective_m(n)
    y <- 2 * x - 1
    if (is.null(v)) {
      jacobian <- matrix(0, current_m, n)
    } else {
      product <- numeric(n)
    }
    curvature <- numeric(n)

    # T0 and T1 at y, with derivatives taken with respect to x.
    t0 <- rep(1, n)
    t1 <- y
    dt0 <- numeric(n)
    dt1 <- rep(2, n)
    d2t0 <- numeric(n)
    d2t1 <- numeric(n)
    for (i in seq_len(current_m)) {
      if (i > 1) {
        # Differentiate T[i] = 2 * y * T[i - 1] - T[i - 2] twice.
        ti <- 2 * y * t1 - t0
        dti <- 4 * t1 + 2 * y * dt1 - dt0
        d2ti <- 8 * dt1 + 2 * y * d2t1 - d2t0
        t0 <- t1
        t1 <- ti
        dt0 <- dt1
        dt1 <- dti
        d2t0 <- d2t1
        d2t1 <- d2ti
      }

      residual <- sum(t1) / n
      if (i %% 2 == 0) {
        residual <- residual + 1 / (i^2 - 1)
      }
      row <- dt1 / n
      if (is.null(v)) {
        jacobian[i, ] <- row
      } else {
        product <- product + sum(row * v) * row
      }
      curvature <- curvature + residual * d2t1
    }

    # Each residual is a sum of univariate polynomials, so its own
    # Hessian contributes only to the diagonal of the exact Hessian.
    if (!is.null(v)) {
      return(2 * product + (2 / n) * curvature * v)
    }
    hessian <- 2 * crossprod(jacobian)
    diag(hessian) <- diag(hessian) + (2 / n) * curvature
    hessian
  }

  list(
    m = NA,
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Chebyquad")
      current_m <- effective_m(n)

      # y is the shifted x
      y <- 2 * par - 1

      t0 <- rep(1, n)
      t1 <- y
      ti <- t1
      fsum <- 0
      for (i in seq_len(current_m)) {
        if (i > 1) {
          ti <- 2 * y * t1 - t0
          t0 <- t1
          t1 <- ti
        }

        fi <- sum(ti) / n
        if (i %% 2 == 0) {
          fi <- fi + 1 / (i^2 - 1)
        }
        fsum <- fsum + fi * fi
      }

      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Chebyquad")
      current_m <- effective_m(n)

      y <- 2 * par - 1

      g0 <- rep(0, n)
      # grad of T1 wrt to shift is 2, but we'll account for that later
      g1 <- rep(1, n)

      t0 <- rep(1, n)
      t1 <- y
      grad <- rep(0, n)

      gi <- g1
      ti <- t1
      for (i in seq_len(current_m)) {
        if (i > 1) {
          # Gn = 2T_old + 2xG_old - G_old_old
          gi <- 2 * t1 + 2 * y * g1 - g0
          g0 <- g1
          g1 <- gi

          # Update T
          ti <- 2 * y * t1 - t0
          t0 <- t1
          t1 <- ti
        }

        # Correct for the fact we want want deriv wrt x, not y
        # G wrt x is 2 * G wrt shifted (y)
        gi <- 2 * gi / n

        fi <- sum(ti) / n
        if (i %% 2 == 0) {
          fi <- fi + 1 / (i^2 - 1)
        }

        grad <- grad + 2 * fi * gi
      }
      grad
    },
    he = function(x) curvature_at(x),

    fg = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Chebyquad")
      current_m <- effective_m(n)

      y <- 2 * par - 1

      g0 <- rep(0, n)
      # grad of T1 wrt to shift is 2, but we'll account for that later
      g1 <- rep(1, n)

      t0 <- rep(1, n)
      t1 <- y

      fsum <- 0
      grad <- rep(0, n)

      gi <- g1
      ti <- t1
      for (i in seq_len(current_m)) {
        if (i > 1) {
          # Gn = 2T_old + 2xG_old - G_old_old
          gi <- 2 * t1 + 2 * y * g1 - g0
          g0 <- g1
          g1 <- gi

          # Update T
          ti <- 2 * y * t1 - t0
          t0 <- t1
          t1 <- ti
        }

        # Correct for the fact we want want deriv wrt x, not y
        # G wrt x is 2 * G wrt shifted (y)
        gi <- 2 * gi / n

        fi <- sum(ti) / n
        if (i %% 2 == 0) {
          fi <- fi + 1 / (i^2 - 1)
        }
        fsum <- fsum + fi * fi
        grad <- grad + 2 * fi * gi
      }
      grad

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 50) {
      n <- validate_dimension(n, "Chebyquad")
      effective_m(n)

      1:n / (n + 1)
    },
    fmin = 3.516874e-3,
    xmin = c(
      0.04315276,
      0.9568472,
      0.2663287,
      0.1930908,
      0.5000000,
      0.8069092,
      0.5000000,
      0.7336713
    ), # n = 8
    hvp = function(par, v) {
      v <- product_direction(par, v)
      curvature_at(par, v)
    }
  )
}
