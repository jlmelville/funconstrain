# Manufactured Nonlinear Springs Problem

Find the equilibrium of a spring network with a known solution on a
square grid. The `quality()` callback checks both the values at grid
points and the slopes along edges. Either can be accurate while the
other is still far from the solution. Set `gamma = 0` for a quadratic
problem or increase it to make the springs nonlinear without moving the
solution.

## Usage

``` r
nonlinear_springs(
  grid_size = 8,
  gamma = 10,
  seed = 101,
  target = c("smooth", "rough")
)
```

## Arguments

- grid_size:

  Number of interior points along each grid direction. Must be a whole
  number of at least three.

- gamma:

  Nonlinearity strength. Must be finite and nonnegative.

- seed:

  Whole-number random seed in `[0, .Machine$integer.max]`.

- target:

  Either `"smooth"` (default) or `"rough"`. For a fixed grid and seed,
  changing `target` or `gamma` leaves the starting point unchanged.

## Value

A list with a numeric starting point `x0`, the minimizing field `xmin`
and `fmin = 0`. Both vectors hold the `n = grid_size^2` interior values
in column-major order. Supply finite parameter vectors in this order to
`fn` (objective), `gr` (gradient), `fg` (a list with both `fn` and `gr`)
and `he` (dense Hessian).

`hvp(par, v)` multiplies the Hessian by a direction of length `n` in the
same order. It computes \$\$h^2 D^T \[(1 + 3\gamma (D x)^2) \odot D
v\]\$\$ using elementwise powers and products on edges. This takes
linear storage in `n`. At a common point the two targets have the same
Hessian.

`quality(par)` returns two relative errors.

- `relative_field_error` is \\\lVert x-x\_\*\rVert_2/\lVert
  x\_\*\rVert_2\\.

- `relative_edge_error` is \\\lVert D(x-x\_\*)\rVert_2/\lVert D
  x\_\*\rVert_2\\.

`configuration` records the constructor arguments and `n`. `data` holds
the grid spacing `h` and oriented `edge_from` and `edge_to` indices.
Index zero denotes a fixed boundary value.

## Details

The network has an interior `grid_size` by `grid_size` grid on the unit
square, with zero boundary values. The grid spacing is
`h = 1 / (grid_size + 1)`. Let `D` take oriented differences along edges
and divide by `h`. Write `z = D x` for the current edge values and
`s = D x_*` for those at the known solution. The objective is \$\$h^2
\sum_e (z_e-s_e)^2\left\\\frac{1}{2}+
\frac{\gamma}{4}\left\[(z_e+s_e)^2+2s_e^2\right\]\right\\.\$\$ Thus the
generated target `x_*` is a known global minimizer, and `gamma = 0`
gives the harmonic member of the family.

Before normalization, the smooth target at interior point `(i, j)` is
\$\$\sin(\pi i h)\sin(\pi j h) + 0.1\sin(3\pi i h)\sin(2\pi j h).\$\$
Scale this field so that `max(abs(D x_*))` is one. For the rough target,
multiply the smooth field by \\(-1)^{i+j}\\ and scale it again to the
same maximum absolute slope. Both fields have zero boundary values.

The start is a seeded Gaussian mixture of the discrete sine basis. Its
coefficient for mode `(p, q)` is divided by \\(p^2+q^2)^{1/2}\\, then
the resulting field is also scaled so that its maximum absolute edge
slope is one.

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
problem <- nonlinear_springs(grid_size = 4, gamma = 10)
problem$fn(problem$x0)
#> [1] 3.337331
problem$quality(problem$xmin)
#> $relative_field_error
#> [1] 0
#> 
#> $relative_edge_error
#> [1] 0
#> 
rough <- nonlinear_springs(grid_size = 4, target = "rough")
rough$hvp(rough$x0, rough$xmin)
#>  [1]  0.7360049 -2.6472763  2.4023438 -3.7511261 -2.8094995  3.6450132
#>  [7] -7.1448214  7.4127841  2.8061562 -1.9520067  6.3978938 -2.9942665
#> [13] -0.5067101  0.5761500 -0.9576722  0.2683290
```
