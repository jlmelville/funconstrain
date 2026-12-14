# DIXON3DQ quadratic

This CUTEst problem penalizes deviations of the first and last
parameters from one and differences between consecutive parameters
starting at the **second** parameter. The first parameter is independent
of the rest. \$\$(x_1 - 1)^2 + (x_n - 1)^2 + \sum\_{i=2}^{n-1}(x_i -
x\_{i+1})^2\$\$

## Usage

``` r
dixon3dq()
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

Use `n >= 2` (default 100), with `m = n` residuals. For `n = 2` the sum
of differences is empty. The starting point is all negative ones.

## Minima

The all-ones vector gives `fmin = 0` for every supported `n`. The stored
`xmin` has length 100.

## References

The [CUTEst definition of
DIXON3DQ](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DIXON3DQ.SIF)
used here cites A. R. Buckley (1989), *Test functions for unconstrained
minimization*, Technical Report 1989CS-3, Dalhousie University, problem
156.

[Andrei's problem 55](https://camo.ici.ro/neculai/TEST-FUNC.pdf#page=10)
also goes by the name DIXON3DQ. It uses \\(x_1 - 2)^2\\ for the first
term and starts the sum at \\i = 1\\. At the all-ones vector that
version gives 1 and the CUTEst version gives 0.

## Examples

``` r
p <- dixon3dq()
p$fg(c(1, 2, 4, 8))
#> $fn
#> [1] 69
#> 
#> $gr
#> [1]  0 -4 -4 22
#> 
p$hvp(p$x0(4), 1:4)
#> [1]  2 -2  0 10
```
