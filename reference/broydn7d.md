# Seven-diagonal Broyden function

BROYDN7D combines the
[`broyden_tri()`](https://jlmelville.github.io/funconstrain/reference/broyden_tri.md)
equations with sums of pairs from opposite halves of the parameter
vector. Use an even `n >= 2` (default 100). All parameters start at one.

## Usage

``` r
broydn7d()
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

With \\x_0=x\_{n+1}=0\\, let \\r_i=(3-2x_i)x_i + 1 - x\_{i-1} -
2x\_{i+1}\\. The objective is \$\$\sum\_{i=1}^n \|r_i\|^{7/3} +
\sum\_{i=1}^{n/2} \|x_i + x\_{i+n/2}\|^{7/3}.\$\$ The exponent is
exactly \\7/3\\ here. Compiling the SIF expression in single precision
can slightly change the result.

## Minima

The SIF file lists a rounded solution value without specifying its
dimension. No reference is stored. The factory returns `NA` for `fmin`
and 100 missing values for `xmin`.

## References

Ph. L. Toint (1978), *Some numerical results using a sparse matrix
updating formula in unconstrained optimization*, Mathematics of
Computation 32, 839-852. See the [CUTEst BROYDN7D
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/BROYDN7D.SIF).

## Examples

``` r
p <- broydn7d()
p$fg(p$x0(10))
#> $fn
#> [1] 34.19842
#> 
#> $gr
#>  [1]  8.212965 10.546298 15.212965 15.212965 15.212965 15.212965 15.212965
#>  [8] 15.212965 10.546298  8.212965
#> 
p$hvp(p$x0(10), 1:10)
#>  [1]  55.43828 122.38890 220.45063 287.40125 354.35187 382.10495 449.05557
#>  [8] 516.00619 514.51236 254.79632
```
