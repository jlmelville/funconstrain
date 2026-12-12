# Chebyquad Function

Test function 35 from the Moré, Garbow and Hillstrom paper.

## Usage

``` r
chebyquad(m = NULL)
```

## Arguments

- m:

  Number of summand functions in the objective function. `NULL` uses
  `m = n`; otherwise, `m` must be equal to or greater than `n`.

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

The objective function is the sum of `m` functions, each of `n`
parameters.

- Dimensions: Number of parameters `n` variable, number of summand
  functions `m >= n`.

- Minima: `f = 0` for `m = n`, `1 <= n <= 7` and `n = 9`;
  `f = 3.51687...e-3` for `m = n = 8`; `f = 6.50395...e-3` for
  `m = n = 10`. The returned `fmin` and `xmin` describe the `n = m = 8`
  example.

The number of parameters, `n`, in the objective function is not
specified when invoking this function. It is implicitly set by the
length of the parameter vector passed to the objective and gradient
functions that this function creates. See the 'Examples' section.

## References

Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981). Testing
unconstrained optimization software. *ACM Transactions on Mathematical
Software (TOMS)*, *7*(1), 17-41. <https://doi.org/10.1145/355934.355936>

Fletcher, R. (1965). Function minimization without evaluating
derivatives - a review. *The Computer Journal*, *8*(1), 33-41.
<https://doi.org/10.1093/comjnl/8.1.33>

## Examples

``` r
cheb <- chebyquad()
# 6 variable problem using the standard starting point
x0_6 <- cheb$x0(n = 6)
res_6 <- stats::optim(x0_6, cheb$fn, cheb$gr, method = "L-BFGS-B")
# Standard starting point with 8 variables
res_8 <- stats::optim(cheb$x0(8), cheb$fn, cheb$gr, method = "L-BFGS-B")
# Create your own 4 variable starting point
res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), cheb$fn, cheb$gr, method =
"L-BFGS-B")

# Use 7 summand functions with 4 parameters
cheb_m7 <- chebyquad(m = 7)
res_n4_m7 <- stats::optim(
  cheb_m7$x0(4), cheb_m7$fn, cheb_m7$gr, method = "L-BFGS-B"
)
```
