#' funconstrain: Test functions for unconstrained minimization.
#'
#' Use [funconstrain_catalog()] to browse the 35 Moré--Garbow--Hillstrom
#' (MGH) problems or selected CUTEst problems. Pass a name from either
#' collection to [funconstrain_problem()] to get a starting point, an
#' objective function and its derivatives for your optimizer.
#' In both collections, `n` is the number of parameters. For least-squares
#' problems, `m` is the number of residuals.
#'
#' @section Manufactured problems:
#'
#' Call these constructors directly, outside both catalogues and the
#' numbered optimx interface. Choose the size when you construct the
#' problem. You get a numeric start `x0`, a solution `xmin` and its value
#' `fmin`, the usual `fn`, `gr`, `fg` and `he` callbacks, and a direct
#' Hessian-vector product `hvp(par, v)`.
#'
#' Use `quality(par)` to check the optimizer's result.
#'
#' - [nonlinear_springs()] checks displacements and slopes along edges.
#' - [psd_factorization()] checks the matrix product and its action on
#'   each target eigenvector.
#' - [mannel()] checks the objective gap and the error in coordinates
#'   where the minimizer lies at a jump in curvature.
#' - [spd_quadratic()] compares the distance to the solution with the
#'   gradient norm as you vary the Hessian spectrum and orientation.
#'
#' @section Selected CUTEst problems:
#'
#' `funconstrain_catalog(collection = "cutest")` lists 16 problems you
#' can run in R without installing [CUTEst](https://github.com/ralna/CUTEst).
#' HIMMELBB has two parameters and TOINTGOR has 50. Choose `n` for the
#' other problems. The default is 100, except for DIXMAANL (90).
#' You can omit `m` for all 16.
#'
#' - [dixon3dq()] is a quadratic with a constant tridiagonal Hessian.
#'   The first parameter is independent of the others.
#' - [arwhead()] couples each of the first `n - 1` parameters to the last.
#'   This gives the Hessian its arrowhead shape.
#' - [bdqrtic()] couples overlapping groups of four parameters to the last
#'   one. Its residuals can't all vanish at the same point.
#' - [curly10()], [curly20()] and [curly30()] have negative curvature near
#'   the start. Each term involves up to 11, 21 or 31 parameters, respectively.
#' - [extrosnb()] links adjacent parameters in one long Rosenbrock chain.
#'   The MGH problem [ex_rosen()] uses independent pairs.
#' - [himmelbb()] has whole curves of minimizers, including both axes.
#' - [cosine()] has a tridiagonal Hessian that depends on the parameters.
#' - [tointgss()] uses overlapping triples and has a known minimum of 10.
#' - [sinquad()] couples each interior parameter to both ends of the vector.
#' - [qing()] has a diagonal Hessian and two choices of sign per parameter
#'   at a minimum.
#' - [msqrtbls()] finds a matrix square root by least squares.
#'   Use a perfect square `n >= 9`.
#' - [tointgor()] penalizes 33 network imbalances. The second derivative
#'   of the penalty jumps when a balance crosses zero.
#' - [broydn7d()] couples opposite halves of a vector of even length.
#' - [dixmaanl()] divides the vector into three equal blocks. Use a
#'   multiple of three for `n`.
#'
#' DIXON3DQ, EXTROSNB, QING and MSQRTBLS each have `m = n` residuals.
#' HIMMELBB has one and BDQRTIC has `2 * (n - 4)`. The other CUTEst problems
#' have no residual count, so their `m_default` entries are `NA`.
#'
#' The help page for each problem links to its definition in the
#' [CUTEst SIF collection](https://github.com/ralna/SIF/tree/54588673de0b7105a0e78d432a767236cbfd27a4).
#'
#' @section Moré--Garbow--Hillstrom problems:
#'
#' The default collection consists of nonlinear least-squares problems. Each
#' objective sums the squares of `m` residuals of the same `n` parameters.
#'
#' \deqn{f\left(\left[x_1, x_2, \ldots, x_n \right ]\right) =
#' \sum_{i = 1}^{m}f_{i}^2\left(\left[x_1, x_2, \ldots, x_n \right ]\right)}{
#' f([x1, x2, ..., xn]) = sum(i = 1:m) fi([x1, x2, ..., xn]) ^ 2}
#'
#' @section Choosing the dimensions:
#'
#' With [funconstrain_problem()], you choose the dimensions once. For example,
#' `funconstrain_problem("ex_rosen", n = 6)` gives you a starting vector
#' of length six and functions that expect six parameters.
#'
#' You can also call a problem's *factory* directly. With
#' `p <- ex_rosen()`, you can use `p$x0(6)` for one run and `p$x0(8)`
#' for the next. The functions in `p` use the length of the parameter
#' vector you pass them.
#'
#' For MGH problems, `m` can be fixed, depend on `n`, or be an argument
#' you can set yourself. Look for `m_configurable` in [funconstrain_catalog()].
#' If it's `TRUE`, you can pass `m` to the factory or to
#' [funconstrain_problem()]. For example, [chebyquad()] defaults to
#' `m = n` and allows any `m >= n`.
#'
#' @section What a catalogue factory returns:
#'
#' Each factory returns a list. To pass a problem to [stats::optim()],
#' you'll usually need just the first three items below.
#'
#' - `x0` gives the suggested starting point. It's a numeric vector for
#'   fixed-size problems. For a variable number of parameters, call
#'   `x0(n)` to choose a size or `x0()` to use the default.
#' - `fn` evaluates the objective at a numeric vector of `n` parameters
#'   and returns a single number.
#' - `gr` returns the gradient at that point as a vector of length `n`.
#' - `fg` returns both results in a list with elements `fn` and `gr`.
#'   This can save work when the calculations share intermediate results.
#' - `he` returns the Hessian as an `n` by `n` matrix.
#' - `hvp(par, v)` multiplies the Hessian at `par` by the direction `v`.
#'   Both arguments are numeric vectors of length `n`. Problems with
#'   variable `n` compute the product directly, which avoids storing the
#'   full matrix. Fixed-size problems use `he`.
#' - `fmin` is a reported minimum value, or `NA_real_` if unavailable.
#' - `xmin` is a corresponding parameter vector, or a vector of missing
#'   values if the factory doesn't store a particular minimizer.
#'
#' Changing `n` or `m` doesn't recalculate `fmin` or `xmin`. A minimum
#' value can apply to more sizes than its stored location. Check the
#' problem's *Minima* section or use [funconstrain_problem()] to check
#' each reference for your chosen dimensions. For [bdqrtic()], [sinquad()]
#' and [broydn7d()] both references have status `"unavailable"` and
#' value `NULL`. For [tointgor()] only the location is unavailable.
#'
#' Some MGH factories also return a field called `m`. It's numeric for
#' [linfun_fr()], [linfun_r1()], [linfun_r1z()] and [trigon()], and `NA`
#' for [beale()], [brown_bs()], [chebyquad()], [freud_roth()], [jenn_samp()],
#' [powell_bs()] and [rosen()]. Other factories omit it. To find the
#' residual count for your chosen dimensions, use
#' `configuration$effective$m` from [funconstrain_problem()].
#'
#' @section Numbered MGH functions:
#'
#' These numbers follow the original paper. Use them with [fufn()] or
#' [fufnrun()] to try the problems with [optimx](https://cran.r-project.org/package=optimx).
#'
#' 1. [rosen()] Rosenbrock function.
#' 2. [freud_roth()] Freudenstein and Roth function.
#' 3. [powell_bs()] Powell badly scaled function.
#' 4. [brown_bs()] Brown badly scaled function.
#' 5. [beale()] Beale function.
#' 6. [jenn_samp()] Jennrich and Sampson function.
#' 7. [helical()] Helical valley function.
#' 8. [bard()] Bard function.
#' 9. [gauss()] Gaussian function.
#' 10. [meyer()] Meyer function.
#' 11. [gulf()] Gulf research and development function.
#' 12. [box_3d()] Box three-dimensional function.
#' 13. [powell_s()] Powell singular function.
#' 14. [wood()] Wood function.
#' 15. [kow_osb()] Kowalik and Osborne function.
#' 16. [brown_den()] Brown and Dennis function.
#' 17. [osborne_1()] Osborne 1 function.
#' 18. [biggs_exp6()] Biggs EXP6 function.
#' 19. [osborne_2()] Osborne 2 function.
#' 20. [watson()] Watson function.
#' 21. [ex_rosen()] Extended Rosenbrock function.
#' 22. [ex_powell()] Extended Powell function.
#' 23. [penalty_1()] Penalty function I.
#' 24. [penalty_2()] Penalty function II.
#' 25. [var_dim()] Variable dimensioned function.
#' 26. [trigon()] Trigonometric function.
#' 27. [brown_al()] Brown almost-linear function.
#' 28. [disc_bv()] Discrete boundary value function.
#' 29. [disc_ie()] Discrete integral equation function.
#' 30. [broyden_tri()] Broyden tridiagonal function.
#' 31. [broyden_band()] Broyden banded function.
#' 32. [linfun_fr()] Linear function - full rank.
#' 33. [linfun_r1()] Linear function - rank 1.
#' 34. [linfun_r1z()] Linear function - rank 1 with zero columns and rows.
#' 35. [chebyquad()] Chebyquad function.
#'
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' @examples
#' # Rosenbrock has n = m = 2.
#' p <- rosen()
#' fit <- stats::optim(
#'   p$x0, p$fn, p$gr, method = "L-BFGS-B"
#' )
#' p$fn(fit$par)
#'
#' # Gulf has n = 3. Choose m.
#' g <- gulf(m = 10)
#' g$fn(g$x0)
#'
#' # Chebyquad defaults to m = n.
#' ch <- chebyquad()
#' ch$fn(ch$x0(5))
#' ch$fn(ch$x0(10))
#'
#' # Keep m = 10 and vary n.
#' lf <- linfun_fr(m = 10)
#' lf$fn(lf$x0(5))
#' lf$fn(lf$x0(10))
#'
#' # A Hessian-vector product for large n
#' q <- funconstrain_problem(
#'   "dixon3dq", n = 10000
#' )
#' v <- rep(1, length(q$x0))
#' head(q$hvp(q$x0, v))
#'
#' @name funconstrain
"_PACKAGE"
