# CURLY10, CURLY20 and CURLY30 quartics

The number in each CUTEst name gives the width \\k\\. Each window
includes its starting parameter and up to \\k\\ more, so a full window
contains \\k + 1\\ parameters. The final windows get progressively
shorter. The window sums are \$\$q_i = \sum\_{j=i}^{\min(i+k,n)}
x_j.\$\$ The objective is \$\$F(x) = \sum\_{i=1}^n (q_i^4 - 20 q_i^2 -
0.1 q_i).\$\$

## Usage

``` r
curly10()

curly20()

curly30()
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

Use `n >= 1` (default 100). There is no residual count `m`. The initial
value of parameter \\i\\ is \\10^{-4} i / (n+1)\\.

## Minima

Both stored references apply to `n = 100`. For any `n`, let \\r\\ be the
positive root of \\4 r^3 - 40 r - 0.1 = 0\\. The quartic is smaller at a
positive argument than at its negative and has just one positive
stationary point. Start with a zero vector. Set the last entry to \\r\\,
then step backwards by \\k+1\\ positions at a time, setting each entry
you visit to \\r\\. Every window then sums to \\r\\, giving the minimum
\\n(r^4 - 20 r^2 - 0.1 r)\\.

## References

N. I. M. Gould, CUTEst
[CURLY10](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/CURLY10.SIF),
[CURLY20](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/CURLY20.SIF)
and
[CURLY30](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/CURLY30.SIF).

## Examples

``` r
p <- curly10()
x <- p$x0(40)
p$fn(x)
#> [1] -0.002421508
v <- cos(seq_along(x))
p$hvp(x, v)[1:3]
#> [1]  56.52088 100.89970  92.33477
```
