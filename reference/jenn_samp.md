# Jennrich and Sampson Function

Test function 6 from the Moré, Garbow and Hillstrom paper.

## Usage

``` r
jenn_samp(m = 10)
```

## Arguments

- m:

  Number of summand functions in the objective function. Should be equal
  to or greater than 2.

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

- Dimensions: Number of parameters `n = 2`, number of summand functions
  `m >= n`.

- Minima: `f = 124.362...` at approximately `x1 = x2 = 0.2578` for
  `m = 10`. The returned `fmin` and `xmin` describe this `m = 10`
  example; a different `m` has different reference values.

## Note

Both parameters are unrestricted. Large positive trial values can cause
exponential overflow. Optional bounds can help a solver avoid overflow,
but change the optimization problem.

## References

Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981). Testing
unconstrained optimization software. *ACM Transactions on Mathematical
Software (TOMS)*, *7*(1), 17-41. <https://doi.org/10.1145/355934.355936>

Jennrich, R. I., & Sampson, P. F. (1968). Application of stepwise
regression to non-linear estimation. *Technometrics*, *10*(1), 63-72.

## Examples

``` r
# Use m = 10 summand functions
fun <- jenn_samp(m = 10)
# Optimize using the standard starting point
x0 <- fun$x0
res_x0 <- stats::optim(x0, fun$fn, fun$gr, method = "BFGS")
# A bounded variant with both parameters restricted to [-1, 1]
res <- stats::optim(c(0.1, 0.2), fun$fn, fun$gr, method = "L-BFGS-B",
lower = -1, upper = 1)

# Use 20 summand functions
fun20 <- jenn_samp(m = 20)
res <- stats::optim(fun20$x0, fun20$fn, fun20$gr, method = "L-BFGS-B",
lower = -1, upper = 1)
```
