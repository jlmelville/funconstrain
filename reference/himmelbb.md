# HIMMELBB two-variable function

The CUTEst problem HIMMELBB has one residual and two parameters, with
starting point \\(-1.2, 1)\\. The objective is
\$\$\left\[xy(1-x)(1-y-x(1-x)^5)\right\]^2.\$\$

## Usage

``` r
himmelbb()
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

## Derivatives

Write the residual as \\a r\\, where \\a = xy(1-x)\\ and \\r =
1-y-x(1-x)^5\\. The second derivative of the residual with respect to
\\x\\ contains \\2 a_x r_x\\. The linked SIF definition omits one
contribution of \\y(1-x)r_x\\. Both `he()` and `hvp()` include the full
product rule here.

## Minima

The stored point \\(0, 0)\\ has `fmin = 0`. Every point on either axis,
the line \\x = 1\\ or the curve \\y = 1-x(1-x)^5\\ also gives zero. At
the origin both the gradient and the Hessian vanish.

## References

D. M. Himmelblau (1972), *Applied Nonlinear Programming*, problem 27.
See the [CUTEst HIMMELBB
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HIMMELBB.SIF).

## Examples

``` r
p <- himmelbb()
p$fg(p$x0)
#> $fn
#> [1] 26656.13
#> 
#> $gr
#> [1] -234250.87   52450.22
#> 
p$hvp(c(0.5, 0.5), c(1, 0))
#> [1] -0.067626953  0.003662109
```
