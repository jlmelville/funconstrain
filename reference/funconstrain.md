# funconstrain: Test functions for unconstrained minimization.

Use
[`funconstrain_catalog()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
to browse the 35 Moré–Garbow–Hillstrom (MGH) problems or selected CUTEst
problems. Pass a name from either collection to
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
to get a starting point, an objective function and its derivatives for
your optimizer. In both collections, `n` is the number of parameters.
For least-squares problems, `m` is the number of residuals.

## Manufactured problems

Call these constructors directly, outside both catalogues and the
numbered optimx interface. Choose the size when you construct the
problem. You get a numeric start `x0`, a solution `xmin` and its value
`fmin`, the usual `fn`, `gr`, `fg` and `he` callbacks, and a direct
Hessian-vector product `hvp(par, v)`.

Use `quality(par)` to check the optimizer's result.

- [`nonlinear_springs()`](https://jlmelville.github.io/funconstrain/reference/nonlinear_springs.md)
  checks displacements and slopes along edges.

- [`psd_factorization()`](https://jlmelville.github.io/funconstrain/reference/psd_factorization.md)
  checks the matrix product and its action on each target eigenvector.

- [`mannel()`](https://jlmelville.github.io/funconstrain/reference/mannel.md)
  checks the objective gap and the error in coordinates where the
  minimizer lies at a jump in curvature.

- [`spd_quadratic()`](https://jlmelville.github.io/funconstrain/reference/spd_quadratic.md)
  compares the distance to the solution with the gradient norm as you
  vary the Hessian spectrum and orientation.

## Selected CUTEst problems

`funconstrain_catalog(collection = "cutest")` lists 16 problems you can
run in R without installing [CUTEst](https://github.com/ralna/CUTEst).
HIMMELBB has two parameters and TOINTGOR has 50. Choose `n` for the
other problems. The default is 100, except for DIXMAANL (90). You can
omit `m` for all 16.

- [`dixon3dq()`](https://jlmelville.github.io/funconstrain/reference/dixon3dq.md)
  is a quadratic with a constant tridiagonal Hessian. The first
  parameter is independent of the others.

- [`arwhead()`](https://jlmelville.github.io/funconstrain/reference/arwhead.md)
  couples each of the first `n - 1` parameters to the last. This gives
  the Hessian its arrowhead shape.

- [`bdqrtic()`](https://jlmelville.github.io/funconstrain/reference/bdqrtic.md)
  couples overlapping groups of four parameters to the last one. Its
  residuals can't all vanish at the same point.

- [`curly10()`](https://jlmelville.github.io/funconstrain/reference/curly10.md),
  [`curly20()`](https://jlmelville.github.io/funconstrain/reference/curly10.md)
  and
  [`curly30()`](https://jlmelville.github.io/funconstrain/reference/curly10.md)
  have negative curvature near the start. Each term involves up to 11,
  21 or 31 parameters, respectively.

- [`extrosnb()`](https://jlmelville.github.io/funconstrain/reference/extrosnb.md)
  links adjacent parameters in one long Rosenbrock chain. The MGH
  problem
  [`ex_rosen()`](https://jlmelville.github.io/funconstrain/reference/ex_rosen.md)
  uses independent pairs.

- [`himmelbb()`](https://jlmelville.github.io/funconstrain/reference/himmelbb.md)
  has whole curves of minimizers, including both axes.

- [`cosine()`](https://jlmelville.github.io/funconstrain/reference/cosine.md)
  has a tridiagonal Hessian that depends on the parameters.

- [`tointgss()`](https://jlmelville.github.io/funconstrain/reference/tointgss.md)
  uses overlapping triples and has a known minimum of 10.

- [`sinquad()`](https://jlmelville.github.io/funconstrain/reference/sinquad.md)
  couples each interior parameter to both ends of the vector.

- [`qing()`](https://jlmelville.github.io/funconstrain/reference/qing.md)
  has a diagonal Hessian and two choices of sign per parameter at a
  minimum.

- [`msqrtbls()`](https://jlmelville.github.io/funconstrain/reference/msqrtbls.md)
  finds a matrix square root by least squares. Use a perfect square
  `n >= 9`.

- [`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md)
  penalizes 33 network imbalances. The second derivative of the penalty
  jumps when a balance crosses zero.

- [`broydn7d()`](https://jlmelville.github.io/funconstrain/reference/broydn7d.md)
  couples opposite halves of a vector of even length.

- [`dixmaanl()`](https://jlmelville.github.io/funconstrain/reference/dixmaanl.md)
  divides the vector into three equal blocks. Use a multiple of three
  for `n`.

DIXON3DQ, EXTROSNB, QING and MSQRTBLS each have `m = n` residuals.
HIMMELBB has one and BDQRTIC has `2 * (n - 4)`. The other CUTEst
problems have no residual count, so their `m_default` entries are `NA`.

The help page for each problem links to its definition in the [CUTEst
SIF
collection](https://github.com/ralna/SIF/tree/54588673de0b7105a0e78d432a767236cbfd27a4).

## Moré–Garbow–Hillstrom problems

The default collection consists of nonlinear least-squares problems.
Each objective sums the squares of `m` residuals of the same `n`
parameters.

\$\$f\left(\left\[x_1, x_2, \ldots, x_n \right \]\right) = \sum\_{i =
1}^{m}f\_{i}^2\left(\left\[x_1, x_2, \ldots, x_n \right \]\right)\$\$

## Choosing the dimensions

With
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md),
you choose the dimensions once. For example,
`funconstrain_problem("ex_rosen", n = 6)` gives you a starting vector of
length six and functions that expect six parameters.

You can also call a problem's *factory* directly. With
`p <- ex_rosen()`, you can use `p$x0(6)` for one run and `p$x0(8)` for
the next. The functions in `p` use the length of the parameter vector
you pass them.

For MGH problems, `m` can be fixed, depend on `n`, or be an argument you
can set yourself. Look for `m_configurable` in
[`funconstrain_catalog()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md).
If it's `TRUE`, you can pass `m` to the factory or to
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md).
For example,
[`chebyquad()`](https://jlmelville.github.io/funconstrain/reference/chebyquad.md)
defaults to `m = n` and allows any `m >= n`.

## What a catalogue factory returns

Each factory returns a list. To pass a problem to
[`stats::optim()`](https://rdrr.io/r/stats/optim.html), you'll usually
need just the first three items below.

- `x0` gives the suggested starting point. It's a numeric vector for
  fixed-size problems. For a variable number of parameters, call `x0(n)`
  to choose a size or `x0()` to use the default.

- `fn` evaluates the objective at a numeric vector of `n` parameters and
  returns a single number.

- `gr` returns the gradient at that point as a vector of length `n`.

- `fg` returns both results in a list with elements `fn` and `gr`. This
  can save work when the calculations share intermediate results.

- `he` returns the Hessian as an `n` by `n` matrix.

- `hvp(par, v)` multiplies the Hessian at `par` by the direction `v`.
  Both arguments are numeric vectors of length `n`. Problems with
  variable `n` compute the product directly, which avoids storing the
  full matrix. Fixed-size problems use `he`.

- `fmin` is a reported minimum value, or `NA_real_` if unavailable.

- `xmin` is a corresponding parameter vector, or a vector of missing
  values if the factory doesn't store a particular minimizer.

Changing `n` or `m` doesn't recalculate `fmin` or `xmin`. A minimum
value can apply to more sizes than its stored location. Check the
problem's *Minima* section or use
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
to check each reference for your chosen dimensions. For
[`bdqrtic()`](https://jlmelville.github.io/funconstrain/reference/bdqrtic.md),
[`sinquad()`](https://jlmelville.github.io/funconstrain/reference/sinquad.md)
and
[`broydn7d()`](https://jlmelville.github.io/funconstrain/reference/broydn7d.md)
both references have status `"unavailable"` and value `NULL`. For
[`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md)
only the location is unavailable.

Some MGH factories also return a field called `m`. It's numeric for
[`linfun_fr()`](https://jlmelville.github.io/funconstrain/reference/linfun_fr.md),
[`linfun_r1()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1.md),
[`linfun_r1z()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1z.md)
and
[`trigon()`](https://jlmelville.github.io/funconstrain/reference/trigon.md),
and `NA` for
[`beale()`](https://jlmelville.github.io/funconstrain/reference/beale.md),
[`brown_bs()`](https://jlmelville.github.io/funconstrain/reference/brown_bs.md),
[`chebyquad()`](https://jlmelville.github.io/funconstrain/reference/chebyquad.md),
[`freud_roth()`](https://jlmelville.github.io/funconstrain/reference/freud_roth.md),
[`jenn_samp()`](https://jlmelville.github.io/funconstrain/reference/jenn_samp.md),
[`powell_bs()`](https://jlmelville.github.io/funconstrain/reference/powell_bs.md)
and
[`rosen()`](https://jlmelville.github.io/funconstrain/reference/rosen.md).
Other factories omit it. To find the residual count for your chosen
dimensions, use `configuration$effective$m` from
[`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md).

## Numbered MGH functions

These numbers follow the original paper. Use them with
[`fufn()`](https://jlmelville.github.io/funconstrain/reference/fufn.md)
or
[`fufnrun()`](https://jlmelville.github.io/funconstrain/reference/fufnrun.md)
to try the problems with
[optimx](https://cran.r-project.org/package=optimx).

1.  [`rosen()`](https://jlmelville.github.io/funconstrain/reference/rosen.md)
    Rosenbrock function.

2.  [`freud_roth()`](https://jlmelville.github.io/funconstrain/reference/freud_roth.md)
    Freudenstein and Roth function.

3.  [`powell_bs()`](https://jlmelville.github.io/funconstrain/reference/powell_bs.md)
    Powell badly scaled function.

4.  [`brown_bs()`](https://jlmelville.github.io/funconstrain/reference/brown_bs.md)
    Brown badly scaled function.

5.  [`beale()`](https://jlmelville.github.io/funconstrain/reference/beale.md)
    Beale function.

6.  [`jenn_samp()`](https://jlmelville.github.io/funconstrain/reference/jenn_samp.md)
    Jennrich and Sampson function.

7.  [`helical()`](https://jlmelville.github.io/funconstrain/reference/helical.md)
    Helical valley function.

8.  [`bard()`](https://jlmelville.github.io/funconstrain/reference/bard.md)
    Bard function.

9.  [`gauss()`](https://jlmelville.github.io/funconstrain/reference/gauss.md)
    Gaussian function.

10. [`meyer()`](https://jlmelville.github.io/funconstrain/reference/meyer.md)
    Meyer function.

11. [`gulf()`](https://jlmelville.github.io/funconstrain/reference/gulf.md)
    Gulf research and development function.

12. [`box_3d()`](https://jlmelville.github.io/funconstrain/reference/box_3d.md)
    Box three-dimensional function.

13. [`powell_s()`](https://jlmelville.github.io/funconstrain/reference/powell_s.md)
    Powell singular function.

14. [`wood()`](https://jlmelville.github.io/funconstrain/reference/wood.md)
    Wood function.

15. [`kow_osb()`](https://jlmelville.github.io/funconstrain/reference/kow_osb.md)
    Kowalik and Osborne function.

16. [`brown_den()`](https://jlmelville.github.io/funconstrain/reference/brown_den.md)
    Brown and Dennis function.

17. [`osborne_1()`](https://jlmelville.github.io/funconstrain/reference/osborne_1.md)
    Osborne 1 function.

18. [`biggs_exp6()`](https://jlmelville.github.io/funconstrain/reference/biggs_exp6.md)
    Biggs EXP6 function.

19. [`osborne_2()`](https://jlmelville.github.io/funconstrain/reference/osborne_2.md)
    Osborne 2 function.

20. [`watson()`](https://jlmelville.github.io/funconstrain/reference/watson.md)
    Watson function.

21. [`ex_rosen()`](https://jlmelville.github.io/funconstrain/reference/ex_rosen.md)
    Extended Rosenbrock function.

22. [`ex_powell()`](https://jlmelville.github.io/funconstrain/reference/ex_powell.md)
    Extended Powell function.

23. [`penalty_1()`](https://jlmelville.github.io/funconstrain/reference/penalty_1.md)
    Penalty function I.

24. [`penalty_2()`](https://jlmelville.github.io/funconstrain/reference/penalty_2.md)
    Penalty function II.

25. [`var_dim()`](https://jlmelville.github.io/funconstrain/reference/var_dim.md)
    Variable dimensioned function.

26. [`trigon()`](https://jlmelville.github.io/funconstrain/reference/trigon.md)
    Trigonometric function.

27. [`brown_al()`](https://jlmelville.github.io/funconstrain/reference/brown_al.md)
    Brown almost-linear function.

28. [`disc_bv()`](https://jlmelville.github.io/funconstrain/reference/disc_bv.md)
    Discrete boundary value function.

29. [`disc_ie()`](https://jlmelville.github.io/funconstrain/reference/disc_ie.md)
    Discrete integral equation function.

30. [`broyden_tri()`](https://jlmelville.github.io/funconstrain/reference/broyden_tri.md)
    Broyden tridiagonal function.

31. [`broyden_band()`](https://jlmelville.github.io/funconstrain/reference/broyden_band.md)
    Broyden banded function.

32. [`linfun_fr()`](https://jlmelville.github.io/funconstrain/reference/linfun_fr.md)
    Linear function - full rank.

33. [`linfun_r1()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1.md)
    Linear function - rank 1.

34. [`linfun_r1z()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1z.md)
    Linear function - rank 1 with zero columns and rows.

35. [`chebyquad()`](https://jlmelville.github.io/funconstrain/reference/chebyquad.md)
    Chebyquad function.

## References

Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981). Testing
unconstrained optimization software. *ACM Transactions on Mathematical
Software (TOMS)*, *7*(1), 17-41. <https://doi.org/10.1145/355934.355936>

## See also

Useful links:

- <https://jlmelville.github.io/funconstrain/>

- <https://github.com/jlmelville/funconstrain>

- Report bugs at <https://github.com/jlmelville/funconstrain/issues>

## Author

**Maintainer**: James Melville <jlmelville@gmail.com>

Authors:

- James Melville <jlmelville@gmail.com>

Other contributors:

- John C Nash <nashjc@uottawa.ca> \[contributor\]

## Examples

``` r
# Rosenbrock has n = m = 2.
p <- rosen()
fit <- stats::optim(
  p$x0, p$fn, p$gr, method = "L-BFGS-B"
)
p$fn(fit$par)
#> [1] 2.267535e-13

# Gulf has n = 3. Choose m.
g <- gulf(m = 10)
g$fn(g$x0)
#> [1] 4.130387

# Chebyquad defaults to m = n.
ch <- chebyquad()
ch$fn(ch$x0(5))
#> [1] 0.05094345
ch$fn(ch$x0(10))
#> [1] 0.03376327

# Keep m = 10 and vary n.
lf <- linfun_fr(m = 10)
lf$fn(lf$x0(5))
#> [1] 25
lf$fn(lf$x0(10))
#> [1] 40

# A Hessian-vector product for large n
q <- funconstrain_problem(
  "dixon3dq", n = 10000
)
v <- rep(1, length(q$x0))
head(q$hvp(q$x0, v))
#> [1] 2 0 0 0 0 0
```
