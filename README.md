# funconstrain

An R Package of Functions for Testing Unconstrained Numerical Optimization.

[![R-CMD-check](https://github.com/jlmelville/funconstrain/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jlmelville/funconstrain/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/gh/jlmelville/funconstrain/graph/badge.svg?token=eR44zzwo9V)](https://app.codecov.io/gh/jlmelville/funconstrain)

`funconstrain` provides pure R test problems for unconstrained optimization.
The default collection contains the 35 problems from
[Moré, Garbow, and Hillstrom](https://doi.org/10.1145/355934.355936) (MGH)
in paper order. A second collection offers six variable-dimensional problems
from [CUTEst](https://github.com/ralna/CUTEst).

## Install

```R
# install.packages("pak")
pak::pak("jlmelville/funconstrain")
```

## Documentation

```R
package?funconstrain
```

The [getting-started
article](https://jlmelville.github.io/funconstrain/articles/getting-started.html)
shows how to discover problems, resolve dimensions, run an optimizer, and
interpret stored references.

## Quick start

Use `funconstrain_problem()` to resolve a named problem to one numeric starting
point, dimension-checked callbacks, and metadata for the effective
configuration:

```R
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

Direct factories remain available when you want the lower-level interface:

```R
raw_problem <- rosen()
names(raw_problem)
```

See `?funconstrain_catalog` for the resolver contract and
`package?funconstrain` for the raw factory contract and full function list.

## Selected CUTEst problems

These independent R implementations run without a CUTEst installation.
Choose a name from the catalogue and a size for your experiment. The default
is 100 parameters. For example, you can evaluate CURLY10 at 10,000 parameters
and multiply the Hessian by a vector without storing a dense matrix.

```R
library(funconstrain)

funconstrain_catalog("cutest")$name
p <- funconstrain_problem(
  "curly10", n = 10000
)
initial <- p$fg(p$x0)
v <- cos(seq_along(p$x0))
product <- p$hvp(p$x0, v)
initial$fn
sum(v * product) / sum(v^2)
```

## Why do this?

I wanted to test numerical optimization routines in R without compiling
CUTEst or writing a parser for its SIF file format. I couldn't find all
35 MGH problems together in one R package, so I implemented the functions
from the paper and calculated their analytical gradients.
[John Nash](https://github.com/nashjc) contributed the MGH Hessians.

## Are the functions correct?

The tests compare all 35 MGH starting points and initial objective values
at the package defaults with values from [Netlib Algorithm 566](https://netlib.org/toms/566.gz).
For both collections they check the callbacks against each other, compare derivatives with
finite differences at selected points, and evaluate stored solutions at the
dimensions they describe.

An optimizer can report success at a local minimum or stop at a saddle point.
The [getting-started article](https://jlmelville.github.io/funconstrain/articles/getting-started.html)
shows how to check the result.

In a separate check on July 7, 2026, I compared the analytical MGH gradients
and Hessians at the test locations with automatic differentiation in PyTorch.

## Is the implementation efficient?

I aim to keep the mathematics easy to follow and translate into other
languages. The implementations use vectorized arithmetic and explicit loops.
When an optimizer needs both the objective and gradient at the same point,
`fg()` can save work by sharing intermediate results. Hessians are dense
matrices, so their storage grows quadratically with the number of parameters.
If you only need the Hessian times a vector, use `hvp(par, v)`. All
problems provide it. The variable-dimensional problems compute the product
directly, while the small fixed-dimensional problems reuse `he(par)`.

## See also

- [CUTEst](https://github.com/ralna/CUTEst) provides a much larger collection.
  Check the problem definition, dimensions and starting point before comparing
  results across implementations.
- I made ample use of the excellent [Derivative Calculator](https://www.derivative-calculator.net/)
to calculate the analytical gradients.
- Shameless plug: I wrote this package to test [mize](https://github.com/jlmelville/mize), an R
package for doing numerical optimization.

## License

[MIT License](https://opensource.org/licenses/MIT).
