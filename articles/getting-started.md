# Getting started with funconstrain

Let’s try out [`stats::optim()`](https://rdrr.io/r/stats/optim.html) on
Rosenbrock’s function. It’s one of the 35 nonlinear least-squares
problems collected by Moré, Garbow and Hillstrom (MGH). We’ll also try a
much larger problem from CUTEst and see how to check an optimizer’s
results against a known minimum.

## Solve your first problem

[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
gives us the starting point (`x0`), the objective function (`fn`) and
its gradient (`gr`). That’s all we need to try BFGS.

``` r

library(funconstrain)

problem <- funconstrain_problem("rosen")
fit <- stats::optim(
  par = problem$x0,
  fn = problem$fn,
  gr = problem$gr,
  method = "BFGS"
)

final_objective <- problem$fn(fit$par)
gradient_inf_norm <- max(abs(problem$gr(fit$par)))

data.frame(
  convergence = fit$convergence,
  final_objective = signif(final_objective, 3),
  gradient_inf_norm = signif(gradient_inf_norm, 3)
)
#>   convergence final_objective gradient_inf_norm
#> 1           0        9.59e-18          2.48e-09
```

A convergence code of zero means that
[`stats::optim()`](https://rdrr.io/r/stats/optim.html) reports
successful completion. The small objective and gradient norm provide a
second check on the returned point.

## Browse the catalogue

[`funconstrain_catalog()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
and `funconstrain_catalog(collection = "mgh")` list the same 35 problems
in paper order. Here `n` counts parameters and `m` counts residuals.

``` r

catalog <- funconstrain_catalog()
catalog_view <- catalog[
  catalog$name %in% c("rosen", "jenn_samp", "ex_rosen", "chebyquad"),
]

knitr::kable(data.frame(
  Problem = paste0(catalog_view$title, " (", catalog_view$name, ")"),
  `Default n` = catalog_view$n_default,
  `Can choose n?` = ifelse(catalog_view$n_kind == "variable", "yes", "no"),
  `Default m` = catalog_view$m_default,
  `Can choose m?` = ifelse(catalog_view$m_configurable, "yes", "no"),
  row.names = NULL,
  check.names = FALSE
))
```

| Problem | Default n | Can choose n? | Default m | Can choose m? |
|:---|---:|:---|---:|:---|
| Rosenbrock Function (rosen) | 2 | no | 2 | no |
| Jennrich and Sampson Function (jenn_samp) | 2 | no | 10 | yes |
| Extended Rosenbrock Function (ex_rosen) | 8 | yes | 8 | no |
| Chebyquad Function (chebyquad) | 50 | yes | 50 | yes |

The [mathematical
definitions](https://jlmelville.github.io/funconstrain/articles/problem-definitions.md)
give the supported dimensions, standard start and equations for every
MGH problem.

### Selected CUTEst problems

How about a problem with 10,000 parameters? Fourteen of the 16 problems
in the `"cutest"` collection let you choose the size. HIMMELBB always
has two parameters and TOINTGOR has 50. They all run entirely in R. Most
variable-size problems follow the [ADNLPProblems default of 100
parameters](https://github.com/JuliaSmoothOptimizers/OptimizationProblems.jl/blob/76667422fbbccca76b891fd271a1d3a2d4872d24/src/ADNLPProblems/ADNLPProblems.jl#L3).
DIXMAANL defaults to 90 so its three blocks have equal sizes.

``` r

cases <- funconstrain_catalog("cutest")
cases[c("name", "n_default", "m_default")]
#>        name n_default m_default
#> 1  dixon3dq       100       100
#> 2   arwhead       100        NA
#> 3   bdqrtic       100       192
#> 4   curly10       100        NA
#> 5   curly20       100        NA
#> 6   curly30       100        NA
#> 7  extrosnb       100       100
#> 8  himmelbb         2         1
#> 9    cosine       100        NA
#> 10 tointgss       100        NA
#> 11  sinquad       100        NA
#> 12     qing       100       100
#> 13 msqrtbls       100       100
#> 14 tointgor        50        NA
#> 15 broydn7d       100        NA
#> 16 dixmaanl        90        NA
```

You can leave out `m` for all 16. DIXON3DQ, EXTROSNB, QING and MSQRTBLS
each have `n` residuals. HIMMELBB has one and BDQRTIC has `2 * (n - 4)`.
For the others the catalogue gives `NA` because there’s no residual
count to set.

Which one should you try?

- [DIXON3DQ](https://jlmelville.github.io/funconstrain/reference/dixon3dq.md)
  is a good first check on a Hessian-vector product. The Hessian is
  tridiagonal and stays the same wherever you evaluate it.
- [ARWHEAD](https://jlmelville.github.io/funconstrain/reference/arwhead.md)
  lets you see what happens when changing just one parameter (the last
  one) affects every term in the sum.
- [BDQRTIC](https://jlmelville.github.io/funconstrain/reference/bdqrtic.md)
  adds overlapping groups of four parameters to that shared last
  parameter. Try it to check how your optimizer decides when to stop if
  the sum of squares can never reach zero.
- [EXTROSNB](https://jlmelville.github.io/funconstrain/reference/extrosnb.md)
  is a way to make Rosenbrock’s function bigger. The MGH [extended
  Rosenbrock](https://jlmelville.github.io/funconstrain/reference/ex_rosen.md)
  uses independent pairs of parameters. EXTROSNB links each pair to the
  next, so a long chain can have very little curvature in some
  directions near the minimum.
- [HIMMELBB](https://jlmelville.github.io/funconstrain/reference/himmelbb.md)
  is small enough to plot. Try different starts and see where you end up
  along its curves of minima.
- [QING](https://jlmelville.github.io/funconstrain/reference/qing.md)
  has a diagonal Hessian. Try starting at the origin and checking the
  curvature. The gradient vanishes there, but the point is a local
  maximum.
- [COSINE](https://jlmelville.github.io/funconstrain/reference/cosine.md)
  couples adjacent parameters. Each term is at least `-1`, so at the
  minimum the objective is `1 - n`.
- [TOINTGSS](https://jlmelville.github.io/funconstrain/reference/tointgss.md)
  has a minimum of 10. How close does your optimizer get by the time it
  reports a small gradient?
- [SINQUAD](https://jlmelville.github.io/funconstrain/reference/sinquad.md)
  couples every interior parameter to both ends of the vector. The
  objective can be negative.
- [MSQRTBLS](https://jlmelville.github.io/funconstrain/reference/msqrtbls.md)
  asks for a matrix square root. Try
  `funconstrain_problem("msqrtbls", n = 49)` for a seven-by-seven
  matrix. The parameters fill the matrix one row at a time.
- [TOINTGOR](https://jlmelville.github.io/funconstrain/reference/tointgor.md)
  penalizes imbalances in a network. Try it when you want a continuous
  gradient with jumps in the Hessian.
- [BROYDN7D](https://jlmelville.github.io/funconstrain/reference/broydn7d.md)
  pairs the first half of the parameters with the second half. Choose an
  even `n`.
- [DIXMAANL](https://jlmelville.github.io/funconstrain/reference/dixmaanl.md)
  has much less curvature near the minimum in the first coordinate than
  in the last. Choose a multiple of three for `n`.
- [CURLY10, CURLY20 and
  CURLY30](https://jlmelville.github.io/funconstrain/reference/curly10.md)
  let you vary how many neighbours interact while keeping `n` fixed.
  Each term uses up to 11, 21 or 31 consecutive parameters,
  respectively. All three have negative curvature at the starting point.

Let’s check that last claim for CURLY10. Pick a direction `v` and use
`hvp()` to multiply the Hessian by `v`. Take the dot product of `v` with
the result and divide by the squared length of `v`. That gives us the
second derivative along a unit vector in that direction.

``` r

large <- funconstrain_problem(
  "curly10",
  n = 10000
)
v <- cos(seq_along(large$x0))
hv <- large$hvp(large$x0, v)
sum(v * hv) / sum(v^2)
#> [1] -86.65347
```

The negative result tells us the objective curves downwards in this
direction. We only needed the 10,000 entries of `hv` to find that out.
The full Hessian would contain 100 million.

## Choose `n` or `m`

For MGH problems, check the catalogue to see which dimensions you can
choose. Here we’ll change the number of parameters in one problem and
the number of residuals in another.

``` r

extended <- funconstrain_problem("ex_rosen", n = 4)
sampled <- funconstrain_problem("jenn_samp", m = 20)

data.frame(
  problem = c(extended$problem$name, sampled$problem$name),
  supplied = c("n = 4", "m = 20"),
  n = c(
    extended$configuration$effective$n,
    sampled$configuration$effective$n
  ),
  m = c(
    extended$configuration$effective$m,
    sampled$configuration$effective$m
  )
)
#>     problem supplied n  m
#> 1  ex_rosen    n = 4 4  4
#> 2 jenn_samp   m = 20 2 20
```

Extended Rosenbrock derives `m = 4` from the chosen `n = 4`. The
Jennrich–Sampson problem keeps its fixed `n = 2` and uses the requested
`m = 20`.

For large configurations, check the starting objective and gradient
before timing a solver. Even with a finite starting vector, the
exponentials in Jennrich–Sampson can overflow as `m` grows.

``` r

initial <- sampled$fg(sampled$x0)
stopifnot(is.finite(initial$fn), all(is.finite(initial$gr)))
```

## Check a reference before using it

Before comparing a result with a stored minimum, check that the
reference applies to the problem you resolved:

``` r

fmin_reference <- problem$reference$fmin
objective_gap <- if (identical(fmin_reference$status, "applicable")) {
  final_objective - fmin_reference$value
} else {
  NA_real_
}

data.frame(
  reference_status = fmin_reference$status,
  objective_gap = signif(objective_gap, 3)
)
#>   reference_status objective_gap
#> 1       applicable      9.59e-18
```

Minimum values and minimizer locations are checked separately. Extended
Rosenbrock at `n = 4` shows why:

``` r

data.frame(
  reference = c("Minimum value", "Minimizer location"),
  status = c(
    extended$reference$fmin$status,
    extended$reference$xmin$status
  ),
  value_stored = c(
    !is.null(extended$reference$fmin$value),
    !is.null(extended$reference$xmin$value)
  )
)
#>            reference         status value_stored
#> 1      Minimum value     applicable         TRUE
#> 2 Minimizer location not_applicable         TRUE
```

The minimum value zero applies at `n = 4`, while the stored minimizer
belongs to the package’s `n = 8` example. For BDQRTIC, the package has
neither a stored minimum nor a minimizer, so both have status
`"unavailable"`. See
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
for the meaning of each status.

## When success is hard to interpret

### A solver can find a local minimum

Try BFGS from the standard Freudenstein and Roth start. Compare the
result with the known global value of zero.

``` r

fr <- funconstrain_problem("freud_roth")
local_fit <- stats::optim(fr$x0, fr$fn, fr$gr, method = "BFGS")
data.frame(
  code = local_fit$convergence,
  objective = fr$fn(local_fit$par),
  gradient_norm = max(abs(fr$gr(local_fit$par))),
  reference = fr$reference$fmin$status,
  minimum = fr$reference$fmin$value
)
#>   code objective gradient_norm  reference minimum
#> 1    0  48.98425  0.0002286172 applicable       0
```

The local minimum near `(11.41, -0.897)` has an objective of about
48.98. Reaching it can give a successful convergence code. The global
minimum is at `(5, 4)`.

### A zero gradient can occur at a saddle point

In the three-variable Brown almost-linear problem, the gradient vanishes
at `(0, 0, 4)`. A small step along `(1, 1, -3)` keeps the two linear
residuals zero and reduces the squared product residual.

``` r

bal <- funconstrain_problem("brown_al", n = 3)
saddle <- c(0, 0, 4)
bal$fg(saddle)
#> $fn
#> [1] 1
#> 
#> $gr
#> [1] 0 0 0
bal$fn(saddle + 0.1 * c(1, 1, -3))
#> [1] 0.927369
```

### Rounding can have a large effect on the gradient

An applicable reference matches the requested dimensions. Its precision
depends on the problem. A rounded minimum value can even give a slightly
negative objective gap. On Meyer, rounding the solution coordinates
barely changes the objective but has a dramatic effect on the gradient.

``` r

fit_problem <- funconstrain_problem("meyer")
solution <- fit_problem$reference$xmin$value
quality <- function(x) {
  values <- fit_problem$fg(x)
  c(objective = values$fn, gradient_norm = max(abs(values$gr)))
}
comparison <- rbind(
  stored = quality(solution),
  rounded = quality(c(0.0056096, 6181.35, 345.2237))
)
comparison
#>         objective gradient_norm
#> stored   87.94586  8.072046e-04
#> rounded  87.94593  5.718958e+04
```

Keep the full precision of the solver’s returned parameters when you
evaluate its gradient. Round the numbers for display afterwards.

## Manufactured problems

How much of a solution can we miss when the objective looks close to its
minimum? We can choose a solution first and build a problem around it.
Call the constructors below directly, outside the MGH and CUTEst
catalogues. Each gives us a starting vector, a known solution for the
size we chose and a `quality(par)` callback.

### Check the displacements and the slopes

[`nonlinear_springs()`](https://jlmelville.github.io/funconstrain/reference/nonlinear_springs.md)
gives us a square grid with a fixed boundary. The default solution
varies smoothly across the grid. For the rough target we flip the signs
at alternate points and rescale to keep the largest absolute edge slope
at one. Both problems start in exactly the same place.

``` r

smooth <- nonlinear_springs()
rough <- nonlinear_springs(target = "rough")
check_springs <- function(p) {
  fit <- stats::optim(p$x0, p$fn, p$gr, method = "BFGS")
  c(code = fit$convergence, value = fit$value, unlist(p$quality(fit$par)))
}
signif(rbind(smooth = check_springs(smooth), rough = check_springs(rough)), 3)
#>        code    value relative_field_error relative_edge_error
#> smooth    0 3.31e-18             6.68e-10            1.83e-09
#> rough     0 1.34e-18             4.91e-09            1.32e-09
```

Why check both errors? Add a little of each solution to the other.

``` r

alternating <- smooth$quality(smooth$xmin + 0.01 * rough$xmin)
gradual <- rough$quality(rough$xmin + 0.01 * smooth$xmin)
rbind(alternating = unlist(alternating), gradual = unlist(gradual))
#>             relative_field_error relative_edge_error
#> alternating          0.001963504         0.010856911
#> gradual              0.050929361         0.009210723
```

The alternating error changes neighbouring displacements in opposite
directions. The field error is below 1%, but the edge error exceeds 1%.
The gradual error moves neighbours together. Now the edge error is below
1% and the field error exceeds 1%. Each error uses the corresponding
target norm as its denominator.

### Look for a missing component

In
[`psd_factorization()`](https://jlmelville.github.io/funconstrain/reference/psd_factorization.md),
we want the product UU^T to match a positive semidefinite matrix.
Rotating the columns of U preserves that product, so comparing the
entries of a fitted factor with `xmin` can penalize a correct answer.

Here’s a factor with the weakest component missing. The two target
eigenvalues are 1 and one millionth.

``` r

psd <- psd_factorization(matrix_size = 8, rank = 2, kappa = 1e6)
u <- matrix(psd$xmin, nrow = 8)
u[, 2] <- 0
incomplete <- as.vector(u)
psd$fn(incomplete)
#> [1] 2.5e-13
errors <- psd$quality(incomplete)
errors
#> $relative_product_error
#> [1] 1e-06
#> 
#> $max_relative_mode_error
#> [1] 1
```

The relative error in the whole product is about one part per million.
But `max_relative_mode_error` is one. It measures how accurately the
product acts on each target eigenvector, divides each error by the
corresponding eigenvalue and reports the worst result. The missing
component has 100% relative error.

Like the other manufactured problems, this one computes Hessian-vector
products directly. The factorization objective and quality checks still
form a dense residual, so keep the row count in mind when choosing a
size.

### Cross a jump in curvature

Every third coordinate in
[`mannel()`](https://jlmelville.github.io/funconstrain/reference/mannel.md)
starts at zero, which is exactly where we want it to end up. Try
`mannel(start = "sine")` if you’d like the optimizer to have some work
to do on those coordinates.

What’s special about zero? Let’s move just the third coordinate a tiny
distance either side of the solution.

``` r

m <- mannel()
check_gap <- function(delta) {
  x <- m$xmin
  x[3] <- delta
  c(
    difference = m$fn(x) - m$fmin,
    gap = m$quality(x)$objective_gap
  )
}
gaps <- rbind(
  left = check_gap(-1e-10),
  right = check_gap(1e-10)
)
gaps
#>       difference   gap
#> left           0 5e-21
#> right          0 5e-19
```

Subtracting the minimum, 49.5, gives us zero both times. But `quality()`
computes the gap directly. The same distance costs us 100 times as much
on the positive side. The gradient is continuous at zero, but there’s no
second derivative there. If you ask for a Hessian or a Hessian-vector
product, you’ll get the curvature from the positive side.

### Rotate a quadratic

With
[`spd_quadratic()`](https://jlmelville.github.io/funconstrain/reference/spd_quadratic.md)
we can give one axis a million times the curvature of the other. How far
should we move from the minimum to start with a gradient of `c(1, 1)`?

``` r

axes <- spd_quadratic(n = 2, kappa = 1e6)
axes$x0
#> [1] 1e+00 1e-06
axes$gr(axes$x0)
#> [1] 1 1
```

We only need to move a millionth of a unit along the second axis. Now
rotate the problem through 45 degrees.

``` r

turned <- spd_quadratic(
  n = 2,
  kappa = 1e6,
  angle = pi / 4
)
turned$x0
#> [1] 0.7071061 0.7071075
zapsmall(turned$gr(turned$x0))
#> [1] 0.000000 1.414214
```

The gradient now points along the second axis. What happened to
`c(1, 1)`? Those are still the components along the two eigenvectors of
the Hessian, which rotated along with the starting point. To change the
components themselves, set `g0`.

## Next steps

For equations and supported dimensions, continue with [Mathematical
definitions of the MGH
problems](https://jlmelville.github.io/funconstrain/articles/problem-definitions.md).
For optimizer examples, see [Using funconstrain with
mize](https://jlmelville.github.io/funconstrain/articles/mize-integration.md)
or [Using the optimx
bridge](https://jlmelville.github.io/funconstrain/articles/optimx-bridge.md).
