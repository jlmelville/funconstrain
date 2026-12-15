# Dixon-Maany function, version L

Use a multiple of three `n >= 3` (default 90). All parameters start at
two. In the CUTEst definition, \\M=n/3\\ is a block size. There is no
residual count `m`.

## Usage

``` r
dixmaanl()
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

## Details

Write \\w_i=(i/n)^2\\. The objective is \$\$1+\sum\_{i=1}^n w_i x_i^2 +
0.26 \sum\_{i=1}^{n-1} x_i^2 (x\_{i+1}+x\_{i+1}^2)^2\$\$ \$\$\quad +
0.26 \sum\_{i=1}^{2M} x_i^2 x\_{i+M}^4 + 0.26 \sum\_{i=1}^M w_i x_i
x\_{i+2M}.\$\$

## Minima

The zero vector attains `fmin = 1` for every supported size. The cross
term for each pair \\(i,i+2M)\\ is bounded in magnitude by \\0.13 w_i
(x_i^2+x\_{i+2M}^2)\\. Since the weights increase, the quadratic part is
positive definite. The stored `xmin` has length 90.

## References

L. C. W. Dixon and Z. Maany (1988), *A family of test problems with
sparse Hessians for unconstrained optimization*, TR 206, Numerical
Optimization Centre, Hatfield Polytechnic. See the [CUTEst DIXMAANL
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DIXMAANL.SIF).

## Examples

``` r
p <- dixmaanl()
p$fg(p$x0(6))
#> $fn
#> [1] 265.0156
#> 
#> $gr
#> [1]  54.20556 116.98222 150.76000 151.53778 135.91222  99.73778
#> 
p$hvp(numeric(6), 1:6)
#> [1]  0.09166667  0.61777778  1.50000000  3.55555556  6.95166667 12.05777778
```
