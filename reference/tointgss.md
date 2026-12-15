# Toint's Gaussian function

In the CUTEst problem TOINTGSS each term depends on three consecutive
parameters. Write \\u_i=x_i-x\_{i+1}\\, \\w_i=x\_{i+2}\\ and
\\c=10/(n-2)\\. The objective is \$\$\sum\_{i=1}^{n-2}(c+w_i^2)
\left(2-\exp\left(-\frac{u_i^2}{0.1+w_i^2}\right)\right).\$\$ Use
`n >= 3` (default 100). All parameters start at three. R evaluates both
`0.1` and `10 / (n - 2)` in double precision. Rounding these constants
during SIF decoding or compilation can give slightly different values
and derivatives.

## Usage

``` r
tointgss()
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

## Minima

Each term is at least \\10/(n-2)\\ because the exponential is at most
one. The zero vector attains `fmin = 10` for every supported `n`. The
stored `xmin` has length 100. For `n = 3`, any point \\(a,a,0)\\ also
attains the minimum.

## References

Ph. L. Toint (1983), *Test problems for partially separable optimization
and results for the routine PSPMIN*, Report 83/4, FUNDP, Namur, problem
21. See the [CUTEst TOINTGSS
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/TOINTGSS.SIF).

## Examples

``` r
p <- tointgss()
p$fg(p$x0(3))
#> $fn
#> [1] 19
#> 
#> $gr
#> [1] 0 0 6
#> 
p$hvp(numeric(3), 1:3)
#> [1] -200  200    6
```
