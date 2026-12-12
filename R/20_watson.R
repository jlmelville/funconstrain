#' Watson Function
#'
#' Test function 20 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `2 <= n <= 31`, number of
#'   summand functions `m = 31`.
#' - Minima: `f = 2.28767...e-3` if `n = 6`;
#'   `f = 1.39976...e-6` if `n = 9`;
#'   `f = 4.72238...e-10` if `n = 12`. The returned `fmin` and `xmin`
#'   describe the `n = 6` example.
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
#' Kowalik, J. S., & Osborne, M. R. (1968).
#' *Methods for unconstrained optimization problems.*
#' New York, NY: Elsevier North-Holland.
#' @examples
#' wat <- watson()
#' # 6 variable problem using the standard starting point
#' x0_6 <- wat$x0(6)
#' res_6 <- stats::optim(x0_6, wat$fn, wat$gr, method = "L-BFGS-B")
#' # Standard starting point with 9 variables
#' x0_9 <- wat$x0(9)
#' res_9 <- stats::optim(x0_9, wat$fn, wat$gr, method = "L-BFGS-B")
#' # Create your own 3 variable starting point
#' res_3 <- stats::optim(c(0.1, 0.2, 0.3), wat$fn, wat$gr, method = "L-BFGS-B")
#' @export
watson <- function() {
  # m = 31
  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Watson", min = 2L, max = 31L)
      fsum <- 0
      for (i in 1:29) {
        ti <- i / 29

        fa <- 0
        fb <- 0

        tij2 <- ti^(0:(n - 2))
        tij1 <- ti^(0:(n - 1))

        fa <- sum(1:(n - 1) * par[2:n] * tij2)
        fb <- sum(par * tij1)

        fi <- fa - fb * fb - 1
        fsum <- fsum + fi * fi
      }
      f30 <- par[1]
      f31 <- par[2] - par[1]^2 - 1

      fsum + f30 * f30 + f31 * f31
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Watson", min = 2L, max = 31L)
      grad <- rep(0, n)
      for (i in 1:29) {
        ti <- i / 29

        fa <- 0
        fb <- 0

        tij2 <- ti^(-1:(n - 2))
        tij1 <- ti^(0:(n - 1))

        fa <- sum(1:(n - 1) * par[2:n] * tij2[2:length(tij2)])
        fb <- sum(par * tij1)

        fi <- fa - fb * fb - 1
        fi2 <- 2 * fi

        grad <- grad + fi2 * (0:(n - 1) * tij2 - 2 * fb * tij1)
      }
      f31 <- par[2] - par[1]^2 - 1

      grad[1] <- grad[1] + 2 * par[1]
      grad[1] <- grad[1] - 4 * par[1] * f31
      grad[2] <- grad[2] + 2 * f31

      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Watson", min = 2L, max = 31L)
      h <- matrix(0.0, ncol = n, nrow = n)
      for (i in 1:29) {
        d1 <- i / 29.0
        d2 <- 1.0
        s1 <- 0.0
        s2 <- x[1]
        for (j in 2:n) {
          s1 <- s1 + (j - 1) * d2 * x[j]
          d2 <- d1 * d2
          s2 <- s2 + d2 * x[j]
        }
        t <- 2.0 * (s1 - s2^2 - 1.0) * d1^2
        s3 <- 2.0 * d1 * s2
        d2 <- 1.0 / d1
        for (j in 1:n) {
          t1 <- (j - 1) - s3
          h[j, j] <- h[j, j] + (t1^2 - t) * d2^2
          d3 <- 1.0 / d1
          if (j > 1) {
            for (k in 1:(j - 1)) {
              h[k, j] <- h[k, j] + (t1 * ((k - 1) - s3) - t) * d2 * d3
              d3 <- d1 * d3
            }
          }
          d2 <- d1 * d2
        }
      }
      t3 <- x[2] - x[1]^2 - 1.0
      h[1, 1] <- h[1, 1] + 1.0 - 2.0 * (t3 - 2.0 * x[1]^2)
      h[2, 2] <- h[2, 2] + 1.0
      h[1, 2] <- h[1, 2] - 2.0 * x[1]

      for (j in 1:(n - 1)) {
        # symmetrize
        for (k in (j + 1):n) {
          h[k, j] <- h[j, k]
        }
      }
      h <- 2.0 * h
      h
    },
    fg = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Watson", min = 2L, max = 31L)

      fsum <- 0
      grad <- rep(0, n)
      for (i in 1:29) {
        ti <- i / 29

        fa <- 0
        fb <- 0

        tij2 <- ti^(-1:(n - 2))
        tij1 <- ti^(0:(n - 1))

        fa <- sum(1:(n - 1) * par[2:n] * tij2[2:length(tij2)])
        fb <- sum(par * tij1)

        fi <- fa - fb * fb - 1
        fi2 <- 2 * fi

        fsum <- fsum + fi * fi
        grad <- grad + fi2 * (0:(n - 1) * tij2 - 2 * fb * tij1)
      }
      f30 <- par[1]
      f31 <- par[2] - par[1]^2 - 1

      fsum <- fsum + f30 * f30 + f31 * f31

      grad[1] <- grad[1] + 2 * par[1]
      grad[1] <- grad[1] - 4 * par[1] * f31
      grad[2] <- grad[2] + 2 * f31

      list(
        fn = fsum,
        gr = grad
      )
    },
    #    x0 = function(n = 15) {
    x0 = function(n = 6) {
      # Modified JN 2022-11-24 to n=6
      n <- validate_dimension(n, "Watson", min = 2L, max = 31L)
      rep(0, n)
    },
    fmin = 2.28767e-3,
    xmin = c(
      -0.01572509,
      1.0124349,
      -0.232991626,
      1.26043009,
      -1.51372892,
      0.9929964
    ),
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Watson", min = 2L, max = 31L)
      # For each squared residual, apply 2 (g g' + r H) to v.
      j <- seq_len(n) - 1
      out <- numeric(n)
      for (i in 1:29) {
        t <- i / 29
        powers <- t^j
        deriv <- j * t^(j - 1)
        b <- sum(par * powers)
        r <- sum(par * deriv) - b^2 - 1
        g <- deriv - 2 * b * powers
        out <- out + 2 * sum(g * v) * g - 4 * r * sum(powers * v) * powers
      }
      r <- par[2] - par[1]^2 - 1
      dr <- v[2] - 2 * par[1] * v[1]
      out[1] <- out[1] + 2 * v[1] - 4 * (r * v[1] + par[1] * dr)
      out[2] <- out[2] + 2 * dr
      out
    }
  )
}
