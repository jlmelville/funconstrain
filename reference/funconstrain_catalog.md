# Discover funconstrain test problems

By default, `funconstrain_catalog()` lists the 35 Moré–Garbow–Hillstrom
(MGH) problems in paper order. Use `collection = "cutest"` to browse the
selected CUTEst problems. Pass a name from either collection to
`funconstrain_problem()` to get a starting point and functions you can
pass to an optimizer.

## Usage

``` r
funconstrain_catalog(collection = "mgh")

funconstrain_problem(name, n = NULL, m = NULL)
```

## Arguments

- collection:

  Either `"mgh"` (the default) or `"cutest"`.

- name:

  A single exact factory name from the `name` column of
  `funconstrain_catalog()`.

- n:

  Optional number of parameters. `NULL` uses the problem default. For
  [`msqrtbls()`](https://jlmelville.github.io/funconstrain/reference/msqrtbls.md)
  choose a perfect square of at least nine. For
  [`broydn7d()`](https://jlmelville.github.io/funconstrain/reference/broydn7d.md)
  choose an even number and for
  [`dixmaanl()`](https://jlmelville.github.io/funconstrain/reference/dixmaanl.md)
  a multiple of three.
  [`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md)
  has exactly 50 parameters.

- m:

  Optional number of residuals. `NULL` uses the default for the chosen
  `n`. When `m_configurable` is `TRUE`, you can choose `m` within the
  range given in the problem's help. Otherwise an explicit `m` must
  match the fixed count or the count derived from `n`. Omit `m` when the
  catalogue lists `NA` for `m_default`.

## Value

`funconstrain_catalog()` returns a data frame with one row per problem.
The columns describe the problem and its default dimensions.

- `number` is the MGH paper number or `NA` for CUTEst.

- `name` is the factory name to pass to `funconstrain_problem()`.

- `title` is the problem title.

- `n_kind` is either `"fixed"` or `"variable"`.

- `n_default` is the default number of parameters.

- `m_configurable` reports whether the factory accepts an `m` argument.

- `m_default` is the residual count at `n_default`, or `NA` if
  undefined.

`funconstrain_problem()` returns a plain list with `fn`, `gr`, `he`,
`fg` and `hvp` callbacks, a concrete numeric `x0` and metadata in
`problem`, `configuration` and `reference`. Each parameter vector must
have length `configuration$effective$n`. The Hessian-vector product
`hvp(par, v)` also takes a numeric direction `v` of that length. It
returns the product as a numeric vector. Variable-dimensional problems
compute it without forming the Hessian.

`configuration` records normalized explicit requests under `requested`
(omitted values remain `NULL`) and concrete integer values under
`effective`. An undefined effective `m` is `NA_integer_`.

Each `fmin` and `xmin` reference record contains `value`, `status`,
`reason`, and `source_configuration`. Status is one of `"applicable"`,
`"not_applicable"`, `"unavailable"`, or `"unknown"`. A stored value is
returned even when it is not applicable so that its documented source
configuration remains inspectable. Unavailable values are `NULL`.
Reasons currently distinguish documented applicability, a source
configuration mismatch, no single stored minimizer, a missing reference
(`"no_stored_reference"`, e.g. the location for
[`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md)),
and an unencoded applicability rule. In `source_configuration`, `n` and
`m` are exact values, `_min` and `_max` suffixes are inclusive bounds,
and an omitted component applies to every package-supported value.

An applicable reference matches the chosen dimensions. Stored values can
be rounded. Evaluate the gradient at the solver's own result when
checking convergence.

## References

Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981). Testing
unconstrained optimization software. *ACM Transactions on Mathematical
Software (TOMS)*, *7*(1), 17-41. <https://doi.org/10.1145/355934.355936>

## Examples

``` r
catalog <- funconstrain_catalog()
catalog[c(1, 20, 35), ]
#>    number      name               title   n_kind n_default m_configurable
#> 1       1     rosen Rosenbrock Function    fixed         2          FALSE
#> 20     20    watson     Watson Function variable         6          FALSE
#> 35     35 chebyquad  Chebyquad Function variable        50           TRUE
#>    m_default
#> 1          2
#> 20        31
#> 35        50
funconstrain_catalog(collection = "cutest")
#>    number     name    title   n_kind n_default m_configurable m_default
#> 1      NA dixon3dq DIXON3DQ variable       100          FALSE       100
#> 2      NA  arwhead  ARWHEAD variable       100          FALSE        NA
#> 3      NA  bdqrtic  BDQRTIC variable       100          FALSE       192
#> 4      NA  curly10  CURLY10 variable       100          FALSE        NA
#> 5      NA  curly20  CURLY20 variable       100          FALSE        NA
#> 6      NA  curly30  CURLY30 variable       100          FALSE        NA
#> 7      NA extrosnb EXTROSNB variable       100          FALSE       100
#> 8      NA himmelbb HIMMELBB    fixed         2          FALSE         1
#> 9      NA   cosine   COSINE variable       100          FALSE        NA
#> 10     NA tointgss TOINTGSS variable       100          FALSE        NA
#> 11     NA  sinquad  SINQUAD variable       100          FALSE        NA
#> 12     NA     qing     QING variable       100          FALSE       100
#> 13     NA msqrtbls MSQRTBLS variable       100          FALSE       100
#> 14     NA tointgor TOINTGOR    fixed        50          FALSE        NA
#> 15     NA broydn7d BROYDN7D variable       100          FALSE        NA
#> 16     NA dixmaanl DIXMAANL variable        90          FALSE        NA
quadratic <- funconstrain_problem("dixon3dq", n = 4)
quadratic$fg(quadratic$x0)
#> $fn
#> [1] 8
#> 
#> $gr
#> [1] -4  0  0 -4
#> 

fixed <- funconstrain_problem("rosen")
fixed$fn(fixed$x0)
#> [1] 24.2

variable_n <- funconstrain_problem("chebyquad", n = 10)
length(variable_n$x0)
#> [1] 10
direction <- seq_along(variable_n$x0)
variable_n$hvp(variable_n$x0, direction)
#>  [1] -22.244124  -1.339306  15.747580 -23.203332  -1.916781  25.523910
#>  [7] -17.363183 -14.202051  46.540509 -73.142236

configurable_m <- funconstrain_problem("jenn_samp", m = 20)
configurable_m$configuration$effective
#> $n
#> [1] 2
#> 
#> $m
#> [1] 20
#> 

different_references <- funconstrain_problem("ex_rosen", n = 4)
different_references$reference$fmin$status
#> [1] "applicable"
different_references$reference$xmin$status
#> [1] "not_applicable"
```
