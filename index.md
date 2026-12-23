# funconstrain

An R Package of Functions for Testing Unconstrained Numerical
Optimization.

[![R-CMD-check](https://github.com/jlmelville/funconstrain/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jlmelville/funconstrain/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/gh/jlmelville/funconstrain/graph/badge.svg?token=eR44zzwo9V)](https://app.codecov.io/gh/jlmelville/funconstrain)

`funconstrain` provides pure R test problems for unconstrained
optimization. The default collection contains the 35 problems from
[Moré, Garbow, and Hillstrom](https://doi.org/10.1145/355934.355936)
(MGH) in paper order. A second collection offers selected problems from
[CUTEst](https://github.com/ralna/CUTEst).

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
shows how to choose a problem, set its dimensions, run an optimizer and
check the result against a known minimum.

## Quick start

To try out BFGS on Rosenbrock’s function, use
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
to get the starting point, objective function and gradient.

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

You can also call the function for a particular problem directly.

``` r

raw_problem <- rosen()
names(raw_problem)
```

See
[`package?funconstrain`](https://jlmelville.github.io/funconstrain/reference/funconstrain.md)
for the full list of problems and
[`?funconstrain_catalog`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
for how to choose the dimensions.

## Selected CUTEst problems

You can run all 16 problems without installing CUTEst. HIMMELBB has two
parameters and TOINTGOR has 50. For the other 14 you can choose `n`.
Suppose you’d like to try CURLY10 with 10,000 parameters. That’s 100
million entries in the Hessian. If you just need the Hessian times a
vector, `hvp()` computes the 10,000 entries of the product directly.

``` r

library(funconstrain)

funconstrain_catalog("cutest")$name
p <- funconstrain_problem(
  "curly10", n = 10000
)
v <- cos(seq_along(p$x0))
product <- p$hvp(p$x0, v)
sum(v * product) / sum(v^2)
```

The result is negative, so the objective curves downwards along this
direction at the starting point. See the [getting-started
article](https://jlmelville.github.io/funconstrain/articles/getting-started.html#selected-cutest-problems)
for help choosing a problem.

## Manufactured problems

How close is the optimizer’s answer to the solution? Call a manufactured
problem directly to get a known solution and a `quality(par)` callback.

``` r

library(funconstrain)

p <- nonlinear_springs(target = "rough")
fit <- stats::optim(p$x0, p$fn, p$gr, method = "BFGS")
p$quality(fit$par)
```

For springs, check the displacements and edge slopes separately. For
[`psd_factorization()`](https://jlmelville.github.io/funconstrain/reference/psd_factorization.md),
even a small overall matrix error can hide a missing component. Try
[`mannel()`](https://jlmelville.github.io/funconstrain/reference/mannel.md)
for a jump in curvature at the solution or
[`spd_quadratic()`](https://jlmelville.github.io/funconstrain/reference/spd_quadratic.md)
to vary the conditioning and orientation of a quadratic. See the [worked
examples](https://jlmelville.github.io/funconstrain/articles/getting-started.html#manufactured-problems).

## Why do this?

I wanted to test numerical optimization routines in R without compiling
CUTEst or writing a parser for its SIF file format. I couldn’t find all
35 MGH problems together in one R package, so I implemented the
functions from the paper and calculated their analytical gradients.
[John Nash](https://github.com/nashjc) contributed the MGH Hessians.

## Are the functions correct?

The tests compare all 35 MGH starting points and initial objective
values at the package defaults with values from [Netlib Algorithm
566](https://netlib.org/toms/566.gz). For both collections the tests
compare derivatives with finite differences at selected points, check
Hessian-vector products against the full Hessian on small problems and
evaluate stored solutions at the dimensions they describe.

An optimizer can report success at a local minimum or stop at a saddle
point. The [getting-started
article](https://jlmelville.github.io/funconstrain/articles/getting-started.html)
shows how to check the result.

In a separate check on July 7, 2026, I compared the analytical MGH
gradients and Hessians at the test locations with automatic
differentiation in PyTorch.

## Is the implementation efficient?

I aim to keep the mathematics easy to follow and translate into other
languages. The implementations use vectorized arithmetic and explicit
loops. When an optimizer needs both the objective and gradient at the
same point, `fg()` can save work by sharing intermediate results.
Hessians are dense matrices, so their storage grows quadratically with
the number of parameters. If you only need the Hessian times a vector,
use `hvp(par, v)`. All problems provide it. The variable-dimensional
problems compute the product directly, while the small fixed-dimensional
problems reuse `he(par)`.

## See also

- [CUTEst](https://github.com/ralna/CUTEst) provides a much larger
  collection. Check the problem definition, dimensions and starting
  point before comparing results across implementations.
- I made ample use of the excellent [Derivative
  Calculator](https://www.derivative-calculator.net/) to calculate the
  analytical gradients.
- [optimx](https://cran.r-project.org/package=optimx) lets you try
  several optimizers on the same problem. The [optimx
  bridge](https://jlmelville.github.io/funconstrain/articles/optimx-bridge.html)
  accepts the original MGH problem numbers.
- I wrote this package to test
  [mize](https://jlmelville.github.io/mize/), my own R package for
  numerical optimization (shameless plug).

## License

`funconstrain` is distributed under the [MIT
License](https://opensource.org/license/mit).

Each CUTEst help page links to its problem definition in Standard Input
Format (SIF). The package implements the objectives and derivatives in
R. The fixed data in
[`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md)
come from the SIF collection under its [BSD 3-Clause
license](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/LICENSE).
Find the installed notice with
`system.file("COPYRIGHTS", package = "funconstrain")`. The SIF files
themselves aren’t bundled with the package.
