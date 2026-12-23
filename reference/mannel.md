# Mannel's Piecewise Quadratic Problem

The gradient is continuous, but the curvature changes by a factor of 100
when a coordinate crosses zero. Every third coordinate is zero at the
solution. Choose `start = "sine"` to move these coordinates away from
zero at the start.

## Usage

``` r
mannel(n = 300, start = c("paper", "sine"))
```

## Arguments

- n:

  Number of variables. Must be a positive multiple of three.

- start:

  The paper's starting point `"paper"` uses `b`. The alternative
  `"sine"` uses `sin(seq_len(n))`.

## Value

A list with starting vector `x0`, unique minimizer `xmin` repeating
`c(0.01, -1, 0)` and minimum `fmin = 0.495 * (n / 3)`. Supply a finite
vector of length `n` to `fn` (objective), `gr` (gradient), `fg` (a list
with both `fn` and `gr`) and `he` (dense Hessian). `hvp(par, v)`
multiplies the diagonal by a direction `v` of length `n` in linear time.

`quality(par)` returns `objective_gap`, the excess over the minimum
computed without subtracting nearly equal objective values, and
`zero_block_error`, the largest absolute value among the coordinates
whose solution is zero.

`configuration` records `n` and `start`. `data$b` holds the vector `b`.

## Details

Let \\b\\ repeat the triple \\(1,-1,0)\\ and write \\x\_+ = \max(0,x)\\
componentwise. The objective and gradient are \$\$f(x) =
\tfrac{1}{2}\lVert x-b\rVert_2^2 + \tfrac{99}{2}\lVert
x\_+\rVert_2^2,\$\$ \$\$\nabla f(x) = x-b+99x\_+.\$\$ The Hessian is
diagonal with entries 1 for negative coordinates and 100 for positive
ones. The second derivative is undefined at zero. As in
[`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md),
`he` and `hvp` use the right-hand value there, which is 100 for this
problem.

## References

Florian Mannel (2025). A Globalization of L-BFGS and the
Barzilai–Borwein Method for Nonconvex Unconstrained Optimization.
*Journal of Optimization Theory and Applications*, 204, 47, Section 5.2.
<https://doi.org/10.1007/s10957-024-02565-5>

## Examples

``` r
p <- mannel()
p$fn(p$x0)
#> [1] 4950
varied <- mannel(n = 6, start = "sine")
varied$quality(varied$x0)
#> $objective_gap
#> [1] 79.40139
#> 
#> $zero_block_error
#> [1] 0.2794155
#> 
varied$hvp(varied$x0, rep(1, 6))
#> [1] 100 100 100   1   1   1
```
