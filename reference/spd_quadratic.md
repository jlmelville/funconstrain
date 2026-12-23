# Positive-Definite Quadratic Problem

Choose the Hessian spectrum and the starting gradient in its eigenbasis.
Rotate the axes to change how the problem looks to the optimizer while
keeping the same initial gradient components along the eigenvectors.

## Usage

``` r
spd_quadratic(
  n = 100,
  kappa = 1000,
  spectrum = "geometric",
  angle = 0,
  g0 = rep(1, n)
)
```

## Arguments

- n:

  Number of variables. Must be a whole number of at least two.

- kappa:

  Condition number of the Hessian. Must be finite and at least one. The
  smallest eigenvalue is 1 and the largest is `kappa`.

- spectrum:

  Use `"geometric"` for equal spacing on a log scale or `"linear"` for
  equal spacing on the original scale. To specify your own spacing,
  supply a numeric vector of length `n` with minimum 0 and maximum 1.
  The eigenvalues are then `kappa^spectrum` in the given order.

- angle:

  Rotation angle in radians, zero by default. Rotate each pair of axes
  `(1, n)`, `(2, n - 1)` and so on by this angle, from the first axis of
  the pair towards the second. An unpaired middle axis stays fixed.

- g0:

  Finite vector of `n` starting gradient components in eigenvalue order.
  The default gives each component the same weight.

## Value

A list with numeric starting point `x0`, unique minimizer
`xmin = numeric(n)` and `fmin = 0`. Supply a finite vector of length `n`
to `fn` (objective), `gr` (gradient), `fg` (a list with both `fn` and
`gr`) and `he` (dense Hessian). `hvp(par, v)` multiplies the Hessian by
a direction `v` of length `n`. Only `he` forms a dense matrix.
Construction and all other callbacks take linear time and storage in
`n`.

`quality(par)` returns `distance`, the Euclidean distance to the
solution, and `gradient_norm`, the Euclidean norm of the gradient.

`configuration` records the constructor arguments. `data$eigenvalues`
holds the eigenvalues in the order used by `g0`.

## Details

Let \\Q\\ be the rotation matrix and \\\lambda\\ the eigenvalues. In
coordinates \\z = Q^T x\\, the objective and gradient are \$\$f(x) =
\tfrac{1}{2} \sum_i \lambda_i z_i^2, \qquad \nabla f(x) = Q \mathop{\rm
diag}(\lambda) z.\$\$ To give the gradient components `g0` at the start,
set \\x_0 = Q (g_0 / \lambda)\\ with componentwise division. With large
`kappa`, rounding the rotated starting point can affect small gradient
components along directions of high curvature.

## Examples

``` r
# Diagonal Hessian with equal starting gradient components
p <- spd_quadratic(n = 2, kappa = 1e6)
p$x0
#> [1] 1e+00 1e-06
p$gr(p$x0)
#> [1] 1 1

# Give the direction of high curvature a smaller component
k <- 2^30
q <- spd_quadratic(n = 2, kappa = k, g0 = c(1, 1 / sqrt(k)))
q$x0
#> [1] 1.000000e+00 2.842171e-14

# Rotate a problem with repeated eigenvalues
r <- spd_quadratic(n = 4, spectrum = c(0, 0, 1, 1), angle = pi / 6)
r$he(r$x0)
#>           [,1]      [,2]      [,3]      [,4]
#> [1,]  250.7500    0.0000    0.0000 -432.5797
#> [2,]    0.0000  250.7500 -432.5797    0.0000
#> [3,]    0.0000 -432.5797  750.2500    0.0000
#> [4,] -432.5797    0.0000    0.0000  750.2500
r$quality(r$x0)
#> $distance
#> [1] 1.414214
#> 
#> $gradient_norm
#> [1] 2
#> 
```
