#' Brown Almost-Linear Function
#'
#' Test function 27 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n` variable, number of summand
#'   functions `m = n`.
#' - Minima: `f = 0` at `(a, a, a, ..., a ^ (1 - n))`, where
#'   `a` satisfies `n * a ^ n - (n + 1) * a ^ (n - 1) + 1 = 0`.
#'   The returned `fmin` is the
#'   dimension-independent zero value, while the returned `xmin` is the
#'   `n = 4` example.
#'
#' For `n >= 3`, the point `c(rep(0, n - 1), n + 1)` is stationary with
#' objective value 1. It is a saddle point. Setting the first `n - 1`
#' coordinates to a small positive `t` and the last to `n + 1 - n * t`
#' keeps all linear residuals zero and decreases the objective.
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
#' Brown, K. M. (1969).
#' A quadratically convergent Newton-like method based upon Gaussian
#' elimination.
#' *SIAM Journal on Numerical Analysis*, *6*(4), 560-569.
#' <https://doi.org/10.1137/0706051>
#'
#' @examples
#' bal <- brown_al()
#' # 6 variable problem using the standard starting point
#' x0_6 <- bal$x0(6)
#' res_6 <- stats::optim(x0_6, bal$fn, bal$gr, method = "L-BFGS-B")
#' # Standard starting point with 8 variables
#' res_8 <- stats::optim(bal$x0(8), bal$fn, bal$gr, method = "L-BFGS-B")
#' # Create your own 4 variable starting point
#' res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), bal$fn, bal$gr,
#'                       method = "L-BFGS-B")
#' @export
brown_al <- function() {
  product_excluding_each <- function(x) {
    n <- length(x)
    prefix <- cumprod(c(1, x[-n]))
    suffix <- rev(cumprod(c(1, rev(x[-1]))))
    prefix * suffix
  }

  list(
    fn = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Brown Almost-Linear")
      fi <- par + sum(par) - (n + 1)
      fi[n] <- prod(par) - 1
      sum(fi * fi)
    },
    gr = function(par) {
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Brown Almost-Linear")
      fi <- par + sum(par) - (n + 1)
      residuals <- if (n > 1) seq_len(n - 1) else integer(0)
      grad <- rep(2 * sum(fi[residuals]), n)
      grad[residuals] <- grad[residuals] + 2 * fi[residuals]
      product_residual <- prod(par) - 1
      grad <- grad +
        2 * product_residual * product_excluding_each(par)
      names(grad) <- names(par)
      grad
    },
    he = function(x) {
      x <- promote_integer(x)
      n <- validate_dimension(length(x), "Brown Almost-Linear")
      # Twice J'J for the n-1 linear residuals, J[i,j] = 1 + (i == j).
      # Filling this constant contribution directly avoids cubic assembly.
      h <- matrix(2 * (n + 1), nrow = n, ncol = n)
      h[n, ] <- 2 * n
      h[, n] <- 2 * n
      diag(h) <- 2 * (n + 2)
      h[n, n] <- 2 * (n - 1)
      pp <- matrix(0.0, nrow = (n + 1), ncol = (n + 1))
      # pp[i,j] = prod(i-1, j)  i,j in 1,(n+1)
      # prod(i,j) = pp[i+1,j] i in 0:n  j in 1:(n+1)
      for (j in (1:n)) {
        #        do j = 1, global_n
        pp[j, j] <- 1 #          prod(j-1,j) = 1.0_rk
        for (k in (j:n)) {
          #      do k = j, global_n
          pp[k + 1, j] <- pp[k, j] * x[k] #   prod(k,j) = prod(k-1,j)*x(k)
        } #          end do
        pp[j + 1, n + 1] <- 1.0 #          prod(j,global_n+1) = 1.0_rk
      } #       end do

      t1 <- pp[n + 1, 1] # prod(global_n,1)
      for (j in 1:n) {
        h[j, j] <- h[j, j] + 2.0 * (pp[j, 1] * pp[n + 1, j + 1])^2
        # h(j,j) += 2 * (prod(j-1,1) * prod(global_n,j+1))**2
        if (j > 1) {
          for (l in 1:(j - 1)) {
            t2 <- pp[l, 1] * pp[j, l + 1] * pp[n + 1, j + 1]
            # t2 = prod(l-1,1) * prod(j-1,l+1) * prod(global_n,j+1)
            h[l, j] <- h[l, j] + 2.0 * t2 * (2.0 * t1 - 1.0)
          }
        }
      }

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
      n <- validate_dimension(length(par), "Brown Almost-Linear")
      fi <- par + sum(par) - (n + 1)
      residuals <- if (n > 1) seq_len(n - 1) else integer(0)
      grad <- rep(2 * sum(fi[residuals]), n)
      grad[residuals] <- grad[residuals] + 2 * fi[residuals]
      product_residual <- prod(par) - 1

      fi[n] <- product_residual
      fsum <- sum(fi * fi)
      grad <- grad +
        2 * product_residual * product_excluding_each(par)
      names(grad) <- names(par)

      list(
        fn = fsum,
        gr = grad
      )
    },
    x0 = function(n = 30) {
      n <- validate_dimension(n, "Brown Almost-Linear")
      rep(0.5, n)
    },
    fmin = 0,
    xmin = rep(1, 4), # n=4 example. MANY OTHERS
    hvp = function(par, v) {
      v <- product_direction(par, v)
      par <- promote_integer(par)
      n <- validate_dimension(length(par), "Brown Almost-Linear")
      # Differentiate prefix and suffix products without division. One or
      # more coordinates may be zero.
      left <- rep(1, n)
      dleft <- numeric(n)
      for (i in seq_len(n - 1)) {
        left[i + 1] <- left[i] * par[i]
        dleft[i + 1] <- dleft[i] * par[i] + left[i] * v[i]
      }
      right <- 1
      dright <- 0
      g <- dg <- numeric(n)
      for (i in n:1) {
        g[i] <- left[i] * right
        dg[i] <- dleft[i] * right + left[i] * dright
        dright <- dright * par[i] + right * v[i]
        right <- right * par[i]
      }
      dr <- v + sum(v)
      dr[n] <- 0
      2 * (dr + sum(dr) + sum(g * v) * g + (right - 1) * dg)
    }
  )
}
