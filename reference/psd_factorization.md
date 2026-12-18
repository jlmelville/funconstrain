# Symmetric Positive Semidefinite Factorization Problem

Find a low-rank factor of a positive semidefinite matrix with a known
spectrum. A small objective can hide large relative errors along
eigenvectors with small eigenvalues. The `quality()` callback checks
those errors as well as the accuracy of the whole matrix.

## Usage

``` r
psd_factorization(matrix_size = 64, rank = 4, kappa = 10, seed = 101)
```

## Arguments

- matrix_size:

  Number of rows in `U`. Must be a whole number.

- rank:

  Number of columns in `U`. Must be a whole number between 2 and
  `matrix_size`.

- kappa:

  Ratio of the largest to smallest positive target eigenvalue. Must be
  finite and at least one. This is not the condition number of the full
  Hessian, which is singular at a minimizer.

- seed:

  Whole-number random seed in `[0, .Machine$integer.max]`.

## Value

A list with a numeric starting point `x0`, one minimizing factor `xmin`
and `fmin = 0`. Both vectors have `n = matrix_size * rank` entries.
Supply finite parameter vectors in the same order to `fn` (objective),
`gr` (gradient), `fg` (a list with both `fn` and `gr`) and `he` (dense
Hessian).

`hvp(par, v)` returns the Hessian times a direction of length `n` in the
same column order. For a direction matrix \\V\\, the product is
\$\$V(U^T U) + U(V^T U + U^T V) - M V.\$\$ Construction, `gr` and `hvp`
keep the target factored. The objective and quality calculations form a
dense `matrix_size` by `matrix_size` residual. The full Hessian has `n`
rows and `n` columns.

`quality(par)` returns two errors that are unchanged by rotations of the
factor columns.

- `relative_product_error` is \\\lVert
  UU^T-M\rVert_F/\lVert\lambda\rVert_2\\.

- `max_relative_mode_error` is the largest value of \\\lVert
  (UU^T-M)q_j\rVert_2/\lambda_j\\ over the columns of \\Q\\. Omitting
  just the weakest mode gives an error of one here, even when the
  overall product error is small.

`configuration` records the constructor arguments and `n`. `data` holds
the target `basis` and positive `eigenvalues`.

## Details

The nonconvex factorization problem is \$\$F(U) = \lVert UU^T - M
\rVert_F^2 / 4,\$\$ where \\r\\ is `rank` and \$\$M = Q \mathop{\rm
diag}(\lambda) Q^T, \qquad \lambda_j = \kappa^{-(j-1)/(r-1)}.\$\$ The
columns of `Q` are the thin QR basis of a seeded Gaussian matrix, with
signs chosen to make the diagonal of the triangular factor positive. The
returned minimizer is \$\$U\_\* = Q \mathop{\rm
diag}(\sqrt{\lambda}).\$\$ The starting factor is an independent seeded
Gaussian matrix scaled to have squared Frobenius norm `sum(lambda)`.
Parameters contain `U` in column-major order. Multiplying `U` on the
right by an orthogonal matrix leaves the objective unchanged.

## Reproducing a problem

Construction uses Mersenne-Twister, Inversion and Rejection. It restores
the caller's [`RNGkind()`](https://rdrr.io/r/base/Random.html) settings
and `.Random.seed`, including an absent seed. R keeps some state outside
`.Random.seed`, such as a cached Box-Muller draw. Use the default
Inversion normal generator to preserve the sequence of normal draws.
Exact values can depend on R and numerical libraries. To reuse the same
arrays across sessions, save the problem with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html).

## Examples

``` r
problem <- psd_factorization(matrix_size = 8, rank = 2)
problem$fn(problem$x0)
#> [1] 0.4026731
problem$quality(problem$xmin)
#> $relative_product_error
#> [1] 0
#> 
#> $max_relative_mode_error
#> [1] 0
#> 
problem$hvp(problem$x0, problem$xmin)
#>  [1] -0.066613859 -0.085405912  0.003918139 -0.284371284 -0.098025495
#>  [6] -0.086970832 -0.135841679 -0.163190862  0.065513692 -0.061315042
#> [11]  0.052906419 -0.044216964  0.061148969 -0.082344453 -0.005965635
#> [16]  0.001013249
```
