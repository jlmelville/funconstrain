# Toint's operations research problem

TOINTGOR has 50 variables, all starting at zero. The columns of the
incidence matrix \\A\\ describe how each variable enters the 33 balances
\\t = Ax - d\\. The objective is \$\$\sum\_{i=1}^{50}\alpha_i
\|x_i\|\log(1+\|x_i\|) + \sum\_{j=1}^{33}\beta_j b(t_j).\$\$ For
negative \\t\\, \\b(t)=t^2\\. For nonnegative \\t\\,
\\b(t)=t^2\log(1+t)\\. The first derivative is continuous at zero, but
the second derivative jumps from two to zero. At zero, `he()` and
`hvp()` use the right-hand value as in CUTEst.

## Usage

``` r
tointgor()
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

## Minima

The SIF file reports `fmin = 1373.90546067`. It gives no corresponding
location. The factory returns 50 missing values for `xmin`.

## References

Ph. L. Toint (1978), *Some numerical results using a sparse matrix
updating formula in unconstrained optimization*, Mathematics of
Computation 32, 839-852. The fixed data come from the [CUTEst TOINTGOR
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/TOINTGOR.SIF).
See `system.file("COPYRIGHTS", package = "funconstrain")` for the
notice.

## Examples

``` r
p <- tointgor()
p$fn(p$x0)
#> [1] 5073.786
p$hvp(p$x0, rep(1, 50))
#>  [1]  -6.8336117   5.9112039  36.3191223   8.5371614  76.2789395  -6.9933003
#>  [7]   4.9852465  -0.8928489  18.1009546   9.1489879  38.9885194  -0.4561389
#> [13]  31.5395315  35.1956705  37.1681781 -33.5885194   4.8725076  20.3938035
#> [19]  13.2875063  62.8341238  70.5984764  13.9416410  -6.9559978  28.5735207
#> [25]  13.5398871  53.8540742   7.7788758  -9.9713957   9.4489879  24.8938035
#> [31]   8.7224078   8.2804631  25.1274552  45.9561318 -19.6274552  -3.0249447
#> [37]  16.1892972  10.7521359  -2.1371614  -9.9300621   1.0391408  83.6961868
#> [43]  58.3198619 -27.3285726 118.0856185  48.6342474  73.0238787  71.2513711
#> [49] -60.3167201  87.2570459
```
