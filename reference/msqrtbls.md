# Dense matrix square root by least squares

In MSQRTBLS, the \\n=p^2\\ parameters fill a square matrix \\X\\ one row
at a time. Use a perfect square `n >= 9` (default 100). The `n`
residuals are the entries of \\X^2 - B^2\\, where both squares are
matrix products. The objective is \$\$\sum\_{i,j} \[(X^2 -
B^2)\_{ij}\]^2.\$\$

## Usage

``` r
msqrtbls()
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

Fill \\S\\ by rows with \\\sin(k^2)\\ for \\k=1,\ldots,n\\. Copy \\S\\
to \\B\\ and set \\B\_{31}=0\\. The starting matrix is \\B - 0.8 S\\, so
its entry in row three, column one can be nonzero. The matrices here use
double precision throughout. SIF decoding can round the starting point
and the entries of \\B^2\\.

## Minima

Both \\B\\ and \\-B\\ attain `fmin = 0` at every supported size. The
stored `xmin` gives the rows of \\B\\ for `n = 100`.

## References

Nocedal and Liu's matrix square root problem, case 1, in Buckley (1989),
*Test functions for unconstrained minimization*, problem 204. See the
[CUTEst MSQRTBLS
definition](https://github.com/ralna/SIF/blob/54588673de0b7105a0e78d432a767236cbfd27a4/MSQRTBLS.SIF).

## Examples

``` r
p <- msqrtbls()
x <- p$x0(49)
p$fn(x)
#> [1] 98.079
matrix(x, 7, byrow = TRUE)
#>             [,1]       [,2]         [,3]        [,4]        [,5]        [,6]
#> [1,]  0.16829420 -0.1513605  0.082423697 -0.05758066 -0.02647035 -0.19835577
#> [2,]  0.18400521 -0.1259776 -0.101273128  0.19976304 -0.09820432 -0.12039997
#> [3,]  0.74407590 -0.1998416 -0.005304204 -0.08081304  0.05587731 -0.17018387
#> [4,]  0.03870059  0.1872945 -0.177190556  0.03520325 -0.10582677  0.02998736
#> [5,] -0.16231363  0.1995607 -0.064307355 -0.03170668  0.18110800 -0.02117952
#> [6,]  0.19913516 -0.1340279 -0.181105442  0.09042667 -0.16024496 -0.04907962
#> [7,]  0.19702407  0.1405030  0.194098337 -0.19811652 -0.08885494 -0.18730508
#>             [,7]
#> [1,] -0.19075053
#> [2,]  0.18790601
#> [3,]  0.18469400
#> [4,] -0.19702718
#> [5,] -0.04386741
#> [6,] -0.19999817
#> [7,]  0.14666676
```
