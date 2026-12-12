#' Gulf Research and Development Function
#'
#' Test function 11 from the Moré, Garbow and Hillstrom paper.
#'
#' The objective function is the sum of `m` functions, each of `n`
#' parameters.
#'
#' - Dimensions: Number of parameters `n = 3`, number of summand
#'   functions `3 <= m <= 100`.
#' - Minima: `f = 0` at `(50, 25, 1.5)` for every valid `m`. The returned
#'   `fmin` and `xmin` are applicable to all valid `m`.
#'
#' The scale `x1` must be nonzero. At an observation with `x2 = y_i` and
#' a negative exponent `x3`, the exponential and its derivatives have limit
#' zero for positive scale. For negative scale the exponential diverges and
#' the callbacks raise an error. For nonnegative exponents a finite objective
#' can still have an undefined gradient or Hessian.
#'
#' Note that the equation as published by Moré, Garbow and Hillstrom (1981)
#' contains an error, where the symbol 'mi' should be interpreted as a minus
#' sign. The corrected version can be found in Jamil and Yang (2013), and no
#' doubt several other publications. The Jamil and Yang equation unfortunately
#' contains its own minor errors, but you can piece together the correct
#' equation from these two sources without too much trouble.
#'
#' @param m Number of summand functions in the objective function. Should be
#'   between 3 and 100, according to the MGH paper. Default value is 99, which
#'   Jamil and Yang (2013) list as the only valid value.
#' @template factory-return
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' Jamil, M., & Yang, X. S. (2013).
#' A literature survey of benchmark functions for global optimisation problems.
#' *International Journal of Mathematical Modelling and Numerical
#' Optimisation*, *4*(2), 150-194.
#' <https://doi.org/10.1504/IJMMNO.2013.055204>
#' <https://arxiv.org/abs/1308.4008>
#'
#' @examples
#' # Use 10 summand functions
#' fun <- gulf(m = 10)
#' # Optimize using the standard starting point
#' x0 <- fun$x0
#' res_x0 <- stats::optim(par = x0, fn = fun$fn, gr = fun$gr, method =
#' "L-BFGS-B")
#' # Use your own starting point
#' res <- stats::optim(c(0.1, 0.2, 0.3), fun$fn, fun$gr, method = "L-BFGS-B")
#'
#' # Use 20 summand functions
#' fun20 <- gulf(m = 20)
#' res <- stats::optim(fun20$x0, fun20$fn, fun20$gr, method = "L-BFGS-B")
#' @export
gulf <- function(m = 99) {
  m <- validate_dimension(
    m,
    "Gulf research and development function",
    min = 3L,
    max = 100L,
    label = "m"
  )

  ti <- seq_len(m) * 0.01
  y <- 25 + (-50 * log(ti))^(2 / 3)

  check_domain <- function(x) {
    validate_dimension(length(x), "Gulf", min = 3L, max = 3L)
    if (x[1] == 0) {
      stop("Gulf: scale must be nonzero", call. = FALSE)
    }
    if (x[1] < 0 && x[3] < 0 && any(x[2] == y)) {
      stop("Gulf: exponential diverges at zero distance", call. = FALSE)
    }
  }

  fg <- function(par) {
    par <- promote_integer(par)
    check_domain(par)
    x1 <- par[1]
    x3 <- par[3]
    distance <- par[2] - y
    power <- abs(distance)^x3
    fi <- expm1(-power / x1) + (1 - ti)

    # For nonnegative powers the squared residual starts with |d|^(2*x3)
    # at ti = 1, but with a constant plus |d|^x3 for interior observations.
    zero <- distance == 0
    if (x3 >= 0 && any(x3 <= ifelse(ti[zero] == 1, 0.5, 1))) {
      stop(
        "Gulf: gradient is undefined at zero distance for this exponent",
        call. = FALSE
      )
    }

    # All admissible zero-distance terms have zero gradient. Exclude them
    # before multiplying the vanishing exponential by an infinite power.
    d <- distance[!zero]
    p <- power[!zero]
    weight <- 2 * exp(-p / x1) * fi[!zero] * p
    dx <- sum(weight / (x1 * x1))
    dy <- -sum(weight * x3 / (x1 * d))
    dz <- -sum(weight * log(abs(d)) / x1)
    list(fn = sum(fi * fi), gr = c(dx, dy, dz))
  }

  fixed_problem(
    fn = function(par) {
      par <- promote_integer(par)
      check_domain(par)
      fi <- expm1(-(abs(par[2] - y)^par[3]) / par[1]) + (1 - ti)
      sum(fi * fi)
    },
    gr = function(par) fg(par)$gr,
    he = function(par) {
      par <- promote_integer(par)
      check_domain(par)
      x1 <- par[1]
      x2 <- par[2]
      x3 <- par[3]
      h <- matrix(0.0, ncol = 3, nrow = 3)
      zero_h22 <- 0
      for (i in 1:m) {
        arg <- ti[i]
        r <- y[i] - x2
        if (isTRUE(r == 0)) {
          if (x3 < 0) {
            next
          }
          # All other entries vanish. The endpoint has leading term
          # |r|^(2*x3)/x1^2; an interior residual has -(2/x1)*(1-arg)*|r|^x3.
          threshold <- if (arg == 1) 1 else 2
          if (x3 < threshold) {
            stop(
              "Gulf: Hessian is undefined at zero distance for this exponent",
              call. = FALSE
            )
          }
          if (x3 == threshold) {
            zero_h22 <- zero_h22 +
              if (arg == 1) 2 / x1^2 else -4 * (1 - arg) / x1
          }
          next
        }
        t1 <- abs(r)^x3 / x1
        t2 <- exp(-t1)
        residual <- expm1(-t1) + (1 - arg)
        t3 <- t1 * t2 * (t1 * t2 + (t1 - 1.0) * residual)
        t <- t1 * t2 * residual
        logr <- log(abs(r))
        h[1, 1] <- h[1, 1] + t3 - t
        h[1, 2] <- h[1, 2] + t3 / r
        h[2, 2] <- h[2, 2] + (t + x3 * t3) / r^2
        h[1, 3] <- h[1, 3] - t3 * logr
        h[2, 3] <- h[2, 3] + (t - x3 * t3 * logr) / r
        h[3, 3] <- h[3, 3] + t3 * logr^2
      }

      h[1, 1] <- h[1, 1] / x1^2
      h[1, 2] <- h[1, 2] * x3 / x1
      h[2, 2] <- h[2, 2] * x3
      h[1, 3] <- h[1, 3] / x1
      h <- 2.0 * h
      h[2, 2] <- h[2, 2] + zero_h22
      h[2, 1] <- h[1, 2]
      h[3, 1] <- h[1, 3]
      h[3, 2] <- h[2, 3]
      h
    },
    fg = fg,
    x0 = c(5, 2.5, 0.15),
    fmin = 0,
    xmin = c(50, 25, 1.5)
  )
}
