# Getting started with funconstrain

`funconstrain` collects the 35 nonlinear least-squares problems used by
Moré, Garbow, and Hillstrom to test optimization software. We will start
by fitting Rosenbrock with
[`stats::optim()`](https://rdrr.io/r/stats/optim.html), then see how to
choose dimensions and use the stored reference values.

## Solve your first problem

[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
returns a starting point and the functions needed by an optimizer:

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

The three fields used by [`optim()`](https://rdrr.io/r/stats/optim.html)
have direct roles: `x0` is the starting vector, `fn` is the objective,
and `gr` is its gradient.

## Browse the catalogue

[`funconstrain_catalog()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
lists all 35 problems in paper order. Here `n` is the number of
parameters and `m` is the number of residual functions:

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
give the exact supported dimensions, standard start, and equations for
every catalogue entry.

## Choose `n` or `m`

For a variable-dimension problem, supply `n`. For a problem whose
residual count can be chosen independently, supply `m`:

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
belongs to the package’s `n = 8` example. Check the status of the
particular reference you intend to use. The [`funconstrain_problem()`
reference](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
documents the complete status and diagnostic vocabulary.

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

## Next steps

For equations and supported dimensions, continue with [Mathematical
definitions of the test
problems](https://jlmelville.github.io/funconstrain/articles/problem-definitions.md).
For optimizer examples, see [Using funconstrain with
mize](https://jlmelville.github.io/funconstrain/articles/mize-integration.md)
or [Using the optimx
bridge](https://jlmelville.github.io/funconstrain/articles/optimx-bridge.md).
