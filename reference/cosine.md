# COSINE function

The CUTEst problem COSINE sums one cosine for each adjacent pair of
parameters. Its Hessian is tridiagonal.
\$\$\sum\_{i=1}^{n-1}\cos(x_i^2 - x\_{i+1}/2)\$\$ Use `n >= 2` (default
100). The starting point is all ones.

## Usage

``` r
cosine()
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

Each cosine is at least \\-1\\. Setting all entries to \\1/4 +
\sqrt{\pi + 1/16}\\ makes each argument equal to \\\pi\\, so the minimum
is \\1-n\\. The stored `fmin = -99` and `xmin` both describe `n = 100`.

## References

N. I. M. Gould (1996), [CUTEst COSINE
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/COSINE.SIF).

## Examples

``` r
p <- cosine()
p$fg(p$x0(2))
#> $fn
#> [1] 0.8775826
#> 
#> $gr
#> [1] -0.9588511  0.2397128
#> 
p$hvp(p$x0(2), 1:2)
#> [1] -2.7140162  0.4387913
```
