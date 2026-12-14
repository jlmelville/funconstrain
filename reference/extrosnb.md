# EXTROSNB nonseparable Rosenbrock function

The CUTEst problem EXTROSNB penalizes the difference between each
parameter after the first and the square of its predecessor. Only the
first parameter has a separate penalty for deviating from one.
\$\$(x_1-1)^2 + 100 \sum\_{i=1}^{n-1}(x\_{i+1}-x_i^2)^2\$\$

## Usage

``` r
extrosnb()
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

Use `n >= 2` (default 100), with `m = n` residuals. The starting point
is all negative ones. For `n = 2` the objective agrees with
[`rosen()`](https://jlmelville.github.io/funconstrain/reference/rosen.md).
For larger dimensions, the overlapping pairs form a single chain. The
MGH problem
[`ex_rosen()`](https://jlmelville.github.io/funconstrain/reference/ex_rosen.md)
uses independent pairs.

## Minima

The first residual vanishes at \\x_1 = 1\\. Each successive residual
then requires the next parameter to equal one. Thus `fmin = 0` for every
supported `n`. The stored all-ones `xmin` has length 100.

At the minimum, a direction \\v\\ whose entries double at each step
leaves every link unchanged to first order. The Hessian-vector product
is \\(2v_1, 0, \ldots, 0)\\. For a long chain this gives very little
curvature along the corresponding unit vector.

## References

Ph. L. Toint (1983), *Test problems for partially separable optimization
and results for the routine PSPMIN*, Report 83/4, FUNDP, Namur, problem
10. See the [CUTEst EXTROSNB
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/EXTROSNB.SIF).

## Examples

``` r
p <- extrosnb()
p$fg(p$x0(3))
#> $fn
#> [1] 804
#> 
#> $gr
#> [1]  -804 -1200  -400
#> 
p$hvp(c(1, 1, 1), c(1, 2, 4))
#> [1] 2 0 0
```
