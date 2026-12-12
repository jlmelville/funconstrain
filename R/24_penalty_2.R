#' Penalty Function II
#'
#' Test function 24 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of summand
#'   functions `m = 2 * n`.
#' - Minima: `f = 9.37629...e-6` if `n = 4`;
#'   `f = 2.93660...e-4` if `n = 10`. The returned `fmin` and `xmin`
#'   describe the `n = 4` example.
#'
#' The number of parameters, `n`, in the objective function is not
#' specified when invoking this function. It is implicitly set by the length of
#' the parameter vector passed to the objective and gradient functions that this
#' function creates. See the 'Examples' section..
#'
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Gill, P. E., Murray, W., & Pitfield, R. A. (1972).
#' *The implementation of two revised quasi-Newton algorithms for
#' unconstrained optimization* (Report NAC-11).
#' Teddington, London: National Physical Laboratory, Division of Numerical
#' Analysis and Computing.
#' @examples
#' pen2 <- penalty_2()
#' # 6 variable problem using the standard starting point
#' x0_6 <- pen2$x0(6)
#' res_6 <- stats::optim(x0_6, pen2$fn, pen2$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(pen2$x0(8), pen2$fn, pen2$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), pen2$fn, pen2$gr,
#'                       method = "L-BFGS-B")
#' @export
penalty_2 <- function() {
  a <- 1e-5
  e <- exp(-0.1)

  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Penalty Function II")
      ex01 <- exp(par * 0.1)
      ei <- exp(1:n * 0.1)

      fsum <- 0

      f1 <- par[1] - 0.2
      fsum <- fsum + f1 * f1

      f2n <- n * par[1] * par[1]
      if (n > 1) {
        for (i in 2:n) {
          yi <- ei[i] + ei[i - 1]
          fi <- ex01[i] + ex01[i - 1] - yi

          fsum <- fsum + a * fi * fi
          f2n <- f2n + (n - i + 1) * par[i] * par[i]
        }
      }
      if (n > 1) {
        for (i in (n + 1):(2 * n - 1)) {
          fi <- ex01[i - n + 1] - e
          fsum <- fsum + a * fi * fi
        }
      }

      f2n <- f2n - 1
      fsum <- fsum + f2n * f2n
      fsum
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Penalty Function II")
      grad <- rep(0, n)
      grad[1] <- grad[1] + 2 * (par[1] - 0.2)
      ex01 <- exp(par * 0.1)
      ei <- exp(1:n * 0.1)

      f2n <- n * par[1] * par[1]
      if (n > 1) {
        for (i in 2:n) {
          yi <- ei[i] + ei[i - 1]
          fi <- (ex01[i] + ex01[i - 1] - yi)

          grad[i] <- grad[i] + 0.2 * fi * a * ex01[i]
          grad[i - 1] <- grad[i - 1] + 0.2 * fi * a * ex01[i - 1]

          f2n <- f2n + (n - i + 1) * par[i] * par[i]
        }
      }

      if (n > 1) {
        for (i in (n + 1):(2 * n - 1)) {
          fi <- ex01[i - n + 1] - e
          grad[i - n + 1] <- grad[i - n + 1] + 0.2 * fi * a * ex01[i - n + 1]
        }
      }

      f2n <- f2n - 1

      for (i in 1:n) {
        grad[i] <- grad[i] + 4 * (n - i + 1) * par[i] * f2n
      }

      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Penalty Function II")
      h <- matrix(0.0, nrow = n, ncol = n)
      t1 <- -1.0
      for (j in 1:n) {
        t1 <- t1 + (n - j + 1) * x[j]^2
      }
      d1 <- exp(0.1)
      d2 <- 1.0
      th <- 4.0 * t1
      s2 <- 0.0
      for (j in 1:n) {
        h[j, j] <- 8.0 * ((n - j + 1) * x[j])^2 + (n - j + 1) * th
        s1 <- exp(x[j] / 10.0)
        if (j > 1) {
          s3 <- s1 + s2 - d2 * (d1 + 1.0)
          h[j, j] <- h[j, j] +
            1.0e-5 * s1 * (s3 + s1 - 1.0 / d1 + 2.0 * s1) / 50.0
          h[j - 1, j - 1] <- h[j - 1, j - 1] + 1.0e-5 * s2 * (s2 + s3) / 50.0
          for (k in 1:(j - 1)) {
            h[k, j] <- 8.0 * (n - j + 1) * (n - k + 1) * x[j] * x[k]
          }
          h[j - 1, j] <- h[j - 1, j] + 1.0e-5 * s1 * s2 / 50.0
        }
        s2 <- s1
        d2 <- d1 * d2
      }
      h[1, 1] <- h[1, 1] + 2.0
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
      n <- validate_dimension(length(par), "Penalty Function II")
      ex01 <- exp(par * 0.1)
      ei <- exp(1:n * 0.1)

      fsum <- 0

      grad <- rep(0, n)
      grad[1] <- grad[1] + 2 * (par[1] - 0.2)

      f1 <- par[1] - 0.2
      fsum <- fsum + f1 * f1
      f2n <- n * par[1] * par[1]

      if (n > 1) {
        for (i in 2:n) {
          yi <- ei[i] + ei[i - 1]
          fi <- (ex01[i] + ex01[i - 1] - yi)
          fsum <- fsum + a * fi * fi

          grad[i] <- grad[i] + 0.2 * fi * a * ex01[i]
          grad[i - 1] <- grad[i - 1] + 0.2 * fi * a * ex01[i - 1]
          f2n <- f2n + (n - i + 1) * par[i] * par[i]
        }
      }

      if (n > 1) {
        for (i in (n + 1):(2 * n - 1)) {
          fi <- ex01[i - n + 1] - e
          fsum <- fsum + a * fi * fi
          grad[i - n + 1] <- grad[i - n + 1] + 0.2 * fi * a * ex01[i - n + 1]
        }
      }

      f2n <- f2n - 1
      fsum <- fsum + f2n * f2n

      for (i in 1:n) {
        grad[i] <- grad[i] + 4 * (n - i + 1) * par[i] * f2n
      }

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 25) {
      n <- validate_dimension(n, "Penalty Function II")
      rep(0.5, n)
    },
    fmin = 9.376293e-6,
    xmin = c(0.1999993, 0.19131669, 0.48010149, 0.5188454), # n=4 case
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Penalty Function II")
      # The quadratic constraint gives a diagonal plus a rank-one term.
      weight <- rev(seq_len(n))
      wx <- weight * par
      out <- 4 * (sum(wx * par) - 1) * weight * v + 8 * sum(wx * v) * wx
      out[1] <- out[1] + 2 * v[1]
      if (n > 1) {
        i <- 2:n
        j <- i - 1
        ex <- exp(0.1 * par)
        target <- exp(0.1 * seq_len(n))
        r <- ex[i] + ex[j] - target[i] - target[j]
        pair <- ex[i] * v[i] + ex[j] * v[j]
        out[j] <- out[j] + 0.02 * a * ex[j] * (pair + r * v[j])
        out[i] <- out[i] +
          0.02 * a * ex[i] * (pair + (r + 2 * ex[i] - e) * v[i])
      }
      out
    }
  )
}
