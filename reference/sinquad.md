# SINQUAD function

The CUTEst problem SINQUAD couples every interior parameter to the first
and last parameters. Write \\s_i=x_i^2-x_1^2+\sin(x_i-x_n)\\ for each
interior term. The objective is \$\$(x_1-1)^4 + (x_n^2-x_1^2)^2 +
\sum\_{i=2}^{n-1}s_i.\$\$ Use `n >= 2` (default 100). All parameters
start at 0.1. At `n = 2` the sum is empty.

## Usage

``` r
sinquad()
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

This follows the historical interpretation preserved by CUTEst as
SINQUAD. The interior terms enter the sum directly. The separate
[SINQUAD2
problem](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/SINQUAD2.SIF)
squares those terms. For example, at \\(1,0,1)\\ SINQUAD gives
\\-1-\sin(1)\\.

## Minima

No reference solution is stored. The factory returns `NA` for `fmin` and
a length-100 vector of missing values for `xmin`.

## References

N. I. M. Gould, [CUTEst SINQUAD
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/SINQUAD.SIF).

## Examples

``` r
p <- sinquad()
p$fg(c(1, 0, 1))
#> $fn
#> [1] -1.841471
#> 
#> $gr
#> [1] -2.0000000  0.5403023 -0.5403023
#> 
p$hvp(p$x0(4), 1:4)
#> [1] 5.48 4.00 6.00 0.24
```
