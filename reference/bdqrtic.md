# BDQRTIC banded quartic

Each window of four adjacent parameters also depends on the last
parameter. For \\i = 1, \ldots, n-4\\, the two residuals are \\3 -
4x_i\\ and \$\$x_i^2 + 2x\_{i+1}^2 + 3x\_{i+2}^2 + 4x\_{i+3}^2 +
5x_n^2.\$\$ The objective sums their squares over all windows.

## Usage

``` r
bdqrtic()
```

## Value

A list with objective `fn`, gradient `gr`, combined value and gradient
`fg`, dense Hessian `he`, direct Hessian-vector product `hvp(par, v)`,
starting point function `x0(n)` and missing references `fmin` and
`xmin`. See
[funconstrain](https://jlmelville.github.io/funconstrain/reference/funconstrain.md)
for callback details.

## Details

Use `n >= 5` (default 100), with `m = 2 * (n - 4)` residuals. The
starting point is all ones.

## Minima

The sum of squares is strictly positive. For example, the first linear
residual vanishes at \\x_1 = 3/4\\, but the first quadratic residual can
only vanish if \\x_1 = 0\\.

No reference minimum is stored. The factory returns `NA_real_` for
`fmin` and a vector of 100 missing values for `xmin`.
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
reports both as `"unavailable"`.

## References

The [CUTEst definition of
BDQRTIC](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/BDQRTIC.SIF)
cites A. R. Conn, N. I. M. Gould, M. Lescrenier and Ph. L. Toint (1988),
*Performance of a multifrontal scheme for partially separable
optimization*, Report 88/4, FUNDP, Namur, problem 61. See also [Andrei's
problem 39](https://camo.ici.ro/neculai/TEST-FUNC.pdf#page=7).

## Examples

``` r
p <- bdqrtic()
p$fg(p$x0(5))
#> $fn
#> [1] 226
#> 
#> $gr
#> [1]  68 120 180 240 300
#> 
p$hvp(p$x0(6), 1:6)
#> [1]  572 1944 3460 5280 3440 8800
```
