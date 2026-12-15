# Qing function

The CUTEst problem QING has `m = n` residuals, each involving just one
parameter. Its Hessian is diagonal. \$\$\sum\_{i=1}^n (x_i^2 - i)^2\$\$
Use `n >= 1` (default 100). The starting point is all ones.

## Usage

``` r
qing()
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

Either sign of \\\sqrt{i}\\ makes the ith residual zero. There are
\\2^n\\ global minimizers with `fmin = 0`. The stored `xmin` uses the
positive roots for `n = 100`. The origin also has zero gradient, but is
a strict local maximum.

## References

[CUTEst QING
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/QING.SIF),
based on the SciPy global optimization benchmarks.

## Examples

``` r
p <- qing()
p$fg(p$x0(3))
#> $fn
#> [1] 5
#> 
#> $gr
#> [1]  0 -4 -8
#> 
p$fn(c(1, -sqrt(2), sqrt(3)))
#> [1] 3.944305e-31
p$hvp(numeric(3), 1:3)
#> [1]  -4 -16 -36
```
