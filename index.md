# funconstrain

An R Package of Functions for Testing Unconstrained Numerical
Optimization.

[![R-CMD-check](https://github.com/jlmelville/funconstrain/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jlmelville/funconstrain/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/gh/jlmelville/funconstrain/graph/badge.svg?token=eR44zzwo9V)](https://app.codecov.io/gh/jlmelville/funconstrain)

`funconstrain` is a pure R implementation of the 35 test functions in
the paper by [Moré, Garbow, and
Hillstrom](https://doi.org/10.1145/355934.355936), useful (to varying
degrees) for testing unconstrained numerical optimization methods such
as steepest descent, Newton, BFGS, L-BFGS, and conjugate gradient.

## Install

``` r

# install.packages("pak")
pak::pak("jlmelville/funconstrain")
```

## Documentation

``` r

package?funconstrain
```

The [getting-started
article](https://jlmelville.github.io/funconstrain/articles/getting-started.html)
shows how to discover problems, resolve dimensions, run an optimizer,
and interpret stored references.

## Quick start

Use
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
to resolve a named problem to one numeric starting point,
dimension-checked callbacks, and metadata for the effective
configuration:

``` r

library(funconstrain)

problem <- funconstrain_problem("rosen")
result <- stats::optim(
  par = problem$x0,
  fn = problem$fn,
  gr = problem$gr,
  method = "BFGS"
)

result$convergence
problem$fn(result$par)
max(abs(problem$gr(result$par)))
```

Direct factories remain available when you want the lower-level
interface:

``` r

raw_problem <- rosen()
names(raw_problem)
```

See
[`?funconstrain_catalog`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
for the resolver contract and
[`package?funconstrain`](https://jlmelville.github.io/funconstrain/reference/funconstrain.md)
for the raw factory contract and full function list.

## Why do this?

For testing numerical optimization routines, the go-to set of test
problems is [CUTEst](https://github.com/ralna/CUTEst). However, if you
aren’t compiling and linking to it directly, you’d have to write a
parser for the SIF file format it uses. Neither of those possibilities
appealed.

Instead, I re-implemented the functions as provided in the paper and
also calculated analytical gradients for them. I did look to see if all
35 problems were implemented in one place in R, but failed to find such
a package.

[John Nash](https://github.com/nashjc) contributed the Hessians.

## Are the functions correct?

The tests compare all 35 standard starting points and initial objective
values at the package defaults with values from [Netlib Algorithm
566](https://netlib.org/toms/566.gz). They also check the callbacks
against each other, compare derivatives with finite differences at
selected points, and evaluate stored solutions at the dimensions they
describe.

An optimizer can report success at a local minimum or stop at a saddle
point. The [getting-started
article](https://jlmelville.github.io/funconstrain/articles/getting-started.html)
shows how to check the result.

In a separate check on July 7, 2026, I compared the analytical gradients
and Hessians at the test locations with automatic differentiation in
PyTorch.

## Is the implementation efficient?

I aim to keep the mathematics easy to follow and translate into other
languages. The implementations use vectorized arithmetic and explicit
loops. When an optimizer needs both the objective and gradient at the
same point, `fg()` can save work by sharing intermediate results.
Hessians are dense matrices, so their storage grows quadratically with
the number of parameters. If you only need the Hessian times a vector,
use `hvp(par, v)`. All 35 problems provide it. The variable-dimensional
problems compute the product directly, while the small fixed-dimensional
problems reuse `he(par)`.

## See also

- The aforementioned [CUTEst](https://github.com/ralna/CUTEst). I
  believe all or nearly all of the test problems in this package are
  implemented in CUTEst, but I make no representation that you will get
  the same results (if there are any differences, assume it’s a bug in
  `funconstrain`).
- I made ample use of the excellent [Derivative
  Calculator](https://www.derivative-calculator.net/) to calculate the
  analytical gradients.
- Shameless plug: I wrote this package to test
  [mize](https://github.com/jlmelville/mize), an R package for doing
  numerical optimization.

## License

[MIT License](https://opensource.org/licenses/MIT).
