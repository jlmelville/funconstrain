#' Positive-Definite Quadratic Problem
#'
#' Choose the Hessian spectrum and the starting gradient in its eigenbasis.
#' Rotate the axes to change how the problem looks to the optimizer while
#' keeping the same initial gradient components along the eigenvectors.
#'
#' @details
#' Let \eqn{Q} be the rotation matrix and \eqn{\lambda} the eigenvalues.
#' In coordinates \eqn{z = Q^T x}, the objective and gradient are
#' \deqn{f(x) = \tfrac{1}{2} \sum_i \lambda_i z_i^2, \qquad
#' \nabla f(x) = Q \mathop{\rm diag}(\lambda) z.}
#' To give the gradient components `g0` at the start, set
#' \eqn{x_0 = Q (g_0 / \lambda)} with componentwise division.
#' With large `kappa`, rounding the rotated starting point can affect
#' small gradient components along directions of high curvature.
#'
#' @param n Number of variables. Must be a whole number of at least two.
#' @param kappa Condition number of the Hessian. Must be finite and at least
#'   one. The smallest eigenvalue is 1 and the largest is `kappa`.
#' @param spectrum Use `"geometric"` for equal spacing on a log scale or
#'   `"linear"` for equal spacing on the original scale. To specify your own
#'   spacing, supply a numeric vector of length `n` with minimum 0 and
#'   maximum 1. The eigenvalues are then `kappa^spectrum` in the given order.
#' @param angle Rotation angle in radians, zero by default. Rotate each pair
#'   of axes `(1, n)`, `(2, n - 1)` and so on by this angle, from the first
#'   axis of the pair towards the second. An unpaired middle axis stays fixed.
#' @param g0 Finite vector of `n` starting gradient components in eigenvalue
#'   order. The default gives each component the same weight.
#'
#' @return A list with numeric starting point `x0`, unique minimizer
#'   `xmin = numeric(n)` and `fmin = 0`. Supply a finite vector of length
#'   `n` to `fn` (objective), `gr` (gradient), `fg` (a list with both `fn`
#'   and `gr`) and `he` (dense Hessian). `hvp(par, v)` multiplies the
#'   Hessian by a direction `v` of length `n`. Only `he` forms a dense
#'   matrix. Construction and all other callbacks take linear time and
#'   storage in `n`.
#'
#'   `quality(par)` returns `distance`, the Euclidean distance to the
#'   solution, and `gradient_norm`, the Euclidean norm of the gradient.
#'
#'   `configuration` records the constructor arguments. `data$eigenvalues`
#'   holds the eigenvalues in the order used by `g0`.
#'
#' @examples
#' # Diagonal Hessian with equal starting gradient components
#' p <- spd_quadratic(n = 2, kappa = 1e6)
#' p$x0
#' p$gr(p$x0)
#'
#' # Give the direction of high curvature a smaller component
#' k <- 2^30
#' q <- spd_quadratic(n = 2, kappa = k, g0 = c(1, 1 / sqrt(k)))
#' q$x0
#'
#' # Rotate a problem with repeated eigenvalues
#' r <- spd_quadratic(n = 4, spectrum = c(0, 0, 1, 1), angle = pi / 6)
#' r$he(r$x0)
#' r$quality(r$x0)
#'
#' @export
spd_quadratic <- function(
  n = 100,
  kappa = 1000,
  spectrum = "geometric",
  angle = 0,
  g0 = rep(1, n)
) {
  problem <- "SPD Quadratic"
  n <- validate_family_whole(n, problem, "n", min = 2L)
  kappa <- validate_family_scalar(kappa, problem, "kappa", min = 1)
  angle <- validate_family_scalar(angle, problem, "angle")
  g0 <- validate_family_parameter(g0, n, problem, "g0")
  if (is.numeric(spectrum)) {
    spectrum <- validate_family_parameter(spectrum, n, problem, "spectrum")
    if (min(spectrum) != 0 || max(spectrum) != 1) {
      stop("spectrum must have minimum 0 and maximum 1", call. = FALSE)
    }
    eigenvalues <- kappa^spectrum
  } else {
    spectrum <- match.arg(spectrum, c("geometric", "linear"))
    eigenvalues <- switch(
      spectrum,
      geometric = kappa^seq(0, 1, length.out = n),
      linear = seq(1, kappa, length.out = n)
    )
  }

  first <- seq_len(n %/% 2L)
  last <- n - first + 1L
  cosine <- cos(angle)
  sine <- sin(angle)
  # Negating the sine applies the transpose of the same rotation.
  rotate <- function(x, s = sine) {
    if (angle == 0) {
      return(x)
    }
    a <- x[first]
    b <- x[last]
    x[first] <- cosine * a - s * b
    x[last] <- s * a + cosine * b
    x
  }
  coordinates <- function(par) {
    rotate(validate_family_parameter(par, n, problem), -sine)
  }
  value <- function(z, scaled) 0.5 * sum(z * scaled)
  he <- function(par) {
    validate_family_parameter(par, n, problem)
    validate_family_product(n, n, problem, "dense Hessian")
    if (angle == 0) {
      return(diag(eigenvalues))
    }
    a <- eigenvalues[first]
    b <- eigenvalues[last]
    diagonal <- eigenvalues
    diagonal[first] <- cosine^2 * a + sine^2 * b
    diagonal[last] <- sine^2 * a + cosine^2 * b
    h <- diag(diagonal)
    h[cbind(first, last)] <- h[cbind(last, first)] <- cosine * sine * (a - b)
    h
  }

  list(
    fn = function(par) {
      z <- coordinates(par)
      value(z, eigenvalues * z)
    },
    gr = function(par) rotate(eigenvalues * coordinates(par)),
    he = he,
    fg = function(par) {
      z <- coordinates(par)
      scaled <- eigenvalues * z
      list(fn = value(z, scaled), gr = rotate(scaled))
    },
    x0 = rotate(g0 / eigenvalues),
    fmin = 0,
    xmin = numeric(n),
    hvp = function(par, v) {
      validate_family_parameter(par, n, problem)
      rotate(eigenvalues * rotate(product_direction(par, v), -sine))
    },
    quality = function(par) {
      z <- coordinates(par)
      list(
        distance = sqrt(sum(z^2)),
        gradient_norm = sqrt(sum((eigenvalues * z)^2))
      )
    },
    configuration = list(
      n = n,
      kappa = kappa,
      spectrum = spectrum,
      angle = angle,
      g0 = g0
    ),
    data = list(eigenvalues = eigenvalues)
  )
}
