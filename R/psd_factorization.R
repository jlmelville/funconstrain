#' Symmetric Positive Semidefinite Factorization Problem
#'
#' Find a low-rank factor of a positive semidefinite matrix with a known
#' spectrum. A small objective can hide large relative errors along
#' eigenvectors with small eigenvalues. The `quality()` callback checks
#' those errors as well as the accuracy of the whole matrix.
#'
#' @details
#' The nonconvex factorization problem is
#' \deqn{F(U) = \lVert UU^T - M \rVert_F^2 / 4,}
#' where \eqn{r} is `rank` and
#' \deqn{M = Q \mathop{\rm diag}(\lambda) Q^T, \qquad
#' \lambda_j = \kappa^{-(j-1)/(r-1)}.}
#' The columns of `Q` are the thin QR basis of a seeded Gaussian matrix,
#' with signs chosen to make the diagonal of the triangular factor positive.
#' The returned minimizer is
#' \deqn{U_* = Q \mathop{\rm diag}(\sqrt{\lambda}).}
#' The starting factor is an independent seeded Gaussian matrix scaled to have
#' squared Frobenius norm `sum(lambda)`. Parameters contain `U` in column-major
#' order. Multiplying `U` on the right by an orthogonal matrix leaves the
#' objective unchanged.
#'
#' @param matrix_size Number of rows in `U`. Must be a whole number.
#' @param rank Number of columns in `U`. Must be a whole number between 2 and
#'   `matrix_size`.
#' @param kappa Ratio of the largest to smallest positive target eigenvalue.
#'   Must be finite and at least one. This is not the condition number of the
#'   full Hessian, which is singular at a minimizer.
#' @param seed Whole-number random seed in `[0, .Machine$integer.max]`.
#'
#' @return A list with a numeric starting point `x0`, one minimizing factor
#'   `xmin` and `fmin = 0`. Both vectors have `n = matrix_size * rank` entries.
#'   Supply finite parameter vectors in the same order to `fn` (objective),
#'   `gr` (gradient), `fg` (a list with both `fn` and `gr`) and `he` (dense
#'   Hessian).
#'
#'   `hvp(par, v)` returns the Hessian times a direction of length `n` in
#'   the same column order. For a direction matrix \eqn{V}, the product is
#'   \deqn{V(U^T U) + U(V^T U + U^T V) - M V.}
#'   Construction, `gr` and `hvp` keep the target factored. The objective
#'   and quality calculations form a dense `matrix_size` by `matrix_size`
#'   residual. The full Hessian has `n` rows and `n` columns.
#'
#'   `quality(par)` returns two errors that are unchanged by rotations of
#'   the factor columns.
#'
#'   - `relative_product_error` is
#'     \eqn{\lVert UU^T-M\rVert_F/\lVert\lambda\rVert_2}.
#'   - `max_relative_mode_error` is the largest value of
#'     \eqn{\lVert (UU^T-M)q_j\rVert_2/\lambda_j} over the columns of
#'     \eqn{Q}. Omitting just the weakest mode gives an error of one here,
#'     even when the overall product error is small.
#'
#'   `configuration` records the constructor arguments and `n`. `data` holds
#'   the target `basis` and positive `eigenvalues`.
#'
#' @template manufactured-rng
#' @examples
#' problem <- psd_factorization(matrix_size = 8, rank = 2)
#' problem$fn(problem$x0)
#' problem$quality(problem$xmin)
#' problem$hvp(problem$x0, problem$xmin)
#'
#' @export
psd_factorization <- function(
  matrix_size = 64,
  rank = 4,
  kappa = 10,
  seed = 101
) {
  problem <- "PSD Factorization"
  matrix_size <- validate_family_whole(
    matrix_size,
    problem,
    "matrix_size",
    min = 2L
  )
  rank <- validate_family_whole(
    rank,
    problem,
    "rank",
    min = 2L,
    max = matrix_size
  )
  kappa <- validate_family_scalar(kappa, problem, "kappa", min = 1)
  seed <- validate_family_whole(seed, problem, "seed", min = 0L)
  n <- validate_family_product(
    matrix_size,
    rank,
    problem,
    "parameter dimension"
  )
  validate_family_product(
    matrix_size,
    matrix_size,
    problem,
    "target matrix dimension"
  )

  generated <- with_family_rng(seed, {
    list(
      target = matrix(stats::rnorm(n), nrow = matrix_size, ncol = rank),
      start = matrix(stats::rnorm(n), nrow = matrix_size, ncol = rank)
    )
  })
  basis <- psd_basis(generated$target)
  eigenvalues <- kappa^(-(seq_len(rank) - 1) / (rank - 1))
  solution <- sweep(basis, 2L, sqrt(eigenvalues), `*`)
  start_scale <- sqrt(sum(eigenvalues)) / sqrt(sum(generated$start^2))
  x0 <- as.vector(start_scale * generated$start)
  xmin <- as.vector(solution)

  as_factor <- function(par) {
    matrix(
      validate_family_parameter(par, n, problem),
      nrow = matrix_size,
      ncol = rank
    )
  }
  # Keep the subtraction in the residual. Expanding its squared norm
  # into three traces loses accuracy near a solution.
  residual_at <- function(u) tcrossprod(u) - tcrossprod(solution)
  value <- function(u) sum(residual_at(u)^2) / 4

  # Apply M = Q diag(lambda) Q^T without building a square target.
  apply_target <- function(u) {
    basis %*% (eigenvalues * crossprod(basis, u))
  }
  gradient <- function(u) {
    as.vector(u %*% crossprod(u) - apply_target(u))
  }
  fg <- function(par) {
    u <- as_factor(par)
    list(fn = value(u), gr = gradient(u))
  }
  hvp <- function(par, v) {
    u <- as_factor(par)
    v <- matrix(product_direction(par, v), nrow = matrix_size)
    # Differentiate U (U^T U) - M U in direction V.
    uv <- crossprod(u, v)
    as.vector(v %*% crossprod(u) + u %*% (uv + t(uv)) - apply_target(v))
  }
  he <- function(par) {
    factor <- as_factor(par)
    validate_family_product(n, n, problem, "dense Hessian")
    factor_gram <- crossprod(factor)
    residual <- residual_at(factor)
    hessian <- matrix(0, nrow = n, ncol = n)
    for (column_block in seq_len(rank)) {
      columns <- seq_len(matrix_size) + (column_block - 1L) * matrix_size
      for (row_block in seq_len(rank)) {
        rows <- seq_len(matrix_size) + (row_block - 1L) * matrix_size
        block <- tcrossprod(factor[, column_block], factor[, row_block])
        diag(block) <- diag(block) + factor_gram[column_block, row_block]
        if (row_block == column_block) {
          block <- block + residual
        }
        hessian[rows, columns] <- block
      }
    }
    hessian
  }
  quality <- function(par) {
    factor <- as_factor(par)
    residual <- residual_at(factor)
    mode_residual <- residual %*% basis
    list(
      relative_product_error = sqrt(sum(residual^2)) / sqrt(sum(eigenvalues^2)),
      max_relative_mode_error = max(
        sqrt(colSums(mode_residual^2)) / eigenvalues
      )
    )
  }

  list(
    fn = function(par) value(as_factor(par)),
    gr = function(par) gradient(as_factor(par)),
    he = he,
    fg = fg,
    x0 = x0,
    fmin = 0,
    xmin = xmin,
    hvp = hvp,
    quality = quality,
    configuration = list(
      matrix_size = matrix_size,
      rank = rank,
      kappa = kappa,
      seed = seed,
      n = n
    ),
    data = list(
      basis = basis,
      eigenvalues = eigenvalues
    )
  )
}

psd_basis <- function(x) {
  decomposition <- qr(x, LAPACK = FALSE)
  basis <- qr.Q(decomposition, complete = FALSE)
  signs <- sign(diag(qr.R(decomposition)))
  signs[signs == 0] <- 1
  sweep(basis, 2L, signs, `*`)
}
