# ARWHEAD quartic

Each term couples one parameter to the last, giving the Hessian its
arrowhead shape. Set \\a_i = x_i^2 + x_n^2\\. The objective is
\$\$\sum\_{i=1}^{n-1} (a_i^2 - 4 x_i + 3).\$\$ To preserve small
positive values near the minimum, the callbacks evaluate each term as
\\(a_i - 1)^2 + 2(x_i - 1)^2 + 2x_n^2\\.

## Usage

``` r
arwhead()
```

## Value

A list containing the core problem contract:

- `fn`: Objective function. It takes a numeric parameter vector and
  returns the scalar objective value.

- `gr`: Gradient function. It takes a numeric parameter vector and
  returns the gradient vector.

- `he`: Hessian function. It takes a numeric parameter vector and
  returns the Hessian matrix of second derivatives.

- `hvp`: Hessian-vector product. `hvp(par, v)` returns the Hessian at
  `par` times `v` as a numeric vector. Supply numeric vectors of the
  same length. Variable-dimensional problems compute the product
  directly.

- `fg`: Combined objective and gradient function. It takes a numeric
  parameter vector and returns a list with members `fn` and `gr`.

- `x0`: Suggested starting point. For fixed-dimension problems this is a
  numeric vector; for variable-dimension problems this is a function
  that returns a numeric vector for a requested `n`.

- `fmin`: A reported minimum objective value.

- `xmin`: A corresponding reported parameter vector, or an `NA` vector
  when no single minimizer is stored.

For problems with variable `n` or configurable `m`, these stored
references may apply only to the configuration described in the
factory's Minima section; they are not recalculated for other choices of
`n` or `m`. In some cases, `fmin` applies more broadly than the stored
`xmin`.

Some factories also include `m`, a metadata field for the number of
summand functions. It is absent for most factories, `NA` for several
legacy fixed problems, and numeric for
[`linfun_fr()`](https://jlmelville.github.io/funconstrain/reference/linfun_fr.md),
[`linfun_r1()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1.md),
[`linfun_r1z()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1z.md),
and
[`trigon()`](https://jlmelville.github.io/funconstrain/reference/trigon.md).
It is not part of the core return contract needed by optimizers.

## Details

Use `n >= 2` (default 100). The starting point is all ones. The
catalogue treats this as a scalar objective with no residual count.

## Minima

The minimum is zero at ones followed by a zero for every supported `n`.
The stored `xmin` has length 100.

## References

The [CUTEst definition of
ARWHEAD](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/ARWHEAD.SIF)
cites A. R. Conn, N. I. M. Gould, M. Lescrenier and Ph. L. Toint (1988),
*Performance of a multifrontal scheme for partially separable
optimization*, Report 88/4, FUNDP, Namur, problem 55. See also [Andrei's
problem 35](https://camo.ici.ro/neculai/TEST-FUNC.pdf#page=7).

## Examples

``` r
p <- arwhead()
p$fg(p$x0(4))
#> $fn
#> [1] 9
#> 
#> $gr
#> [1]  4  4  4 24
#> 
p$he(c(1, 2, 3, 0))
#>      [,1] [,2] [,3] [,4]
#> [1,]   12    0    0    0
#> [2,]    0   48    0    0
#> [3,]    0    0  108    0
#> [4,]    0    0    0   56
```
