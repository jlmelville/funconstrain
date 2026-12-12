# Trigonometric Function

Test function 26 from the Moré, Garbow and Hillstrom paper.

## Usage

``` r
trigon()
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
and `trigon()`. It is not part of the core return contract needed by
optimizers.

## Details

The objective function is the sum of `m` functions, each of `n`
parameters.

- Dimensions: Number of parameters `n` variable, number of summand
  functions `m = n`.

- Minima: `f = 0` at `rep(0, n)` for every valid `n`, but there are many
  others. The returned `fmin` is this dimension-independent value, while
  the returned `xmin` is the `n = 4` example.

The number of parameters, `n`, in the objective function is not
specified when invoking this function. It is implicitly set by the
length of the parameter vector passed to the objective and gradient
functions that this function creates. See the 'Examples' section.

## Note

It seems to be extremely difficult to reach the global minimum for any
`n` from the starting location using the typical gradient-based methods
(e.g. conjugate gradient, BFGS, L-BFGS).

## References

Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981). Testing
unconstrained optimization software. *ACM Transactions on Mathematical
Software (TOMS)*, *7*(1), 17-41. <https://doi.org/10.1145/355934.355936>

Spedicato, E. (1975). *Computational experience with quasi-Newton
algorithms for minimization problems of moderately large size* (Report
CISE-N-175). Segrate, Milano: Computing Center, CISE.

## Examples

``` r
trig <- trigon()
# 6 variable problem using the standard starting point
x0_6 <- trig$x0(6)
res_6 <- stats::optim(x0_6, trig$fn, trig$gr, method = "L-BFGS-B")
# Standard starting point with 8 variables
res_8 <- stats::optim(trig$x0(8), trig$fn, trig$gr, method = "L-BFGS-B")
# Create your own 4 variable starting point
res_4 <- stats::optim(c(0.1, 0.2, 0.3, 0.4), trig$fn, trig$gr,
                      method = "L-BFGS-B")
```
