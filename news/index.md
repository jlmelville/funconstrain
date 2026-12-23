# Changelog

## funconstrain (development version)

- [`mannel()`](https://jlmelville.github.io/funconstrain/reference/mannel.md)
  provides a piecewise quadratic with a continuous gradient and jumps in
  curvature. Choose the paper’s start or `start = "sine"`.
- [`spd_quadratic()`](https://jlmelville.github.io/funconstrain/reference/spd_quadratic.md)
  lets you vary the condition number, eigenvalue spacing, rotation and
  starting gradient of a positive-definite quadratic.
- [`nonlinear_springs()`](https://jlmelville.github.io/funconstrain/reference/nonlinear_springs.md)
  and
  [`psd_factorization()`](https://jlmelville.github.io/funconstrain/reference/psd_factorization.md)
  provide known solutions, direct Hessian-vector products and
  `quality(par)` to check what an optimizer recovered. Choose
  `target = "rough"` in the spring problem to alternate the signs of the
  smooth solution while keeping the same seeded start. Call these
  constructors directly outside the catalogues.
- [`linfun_r1()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1.md)
  and
  [`linfun_r1z()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1z.md)
  now lose less precision when large terms in the weighted sum cancel.
  This can change when an optimizer meets its gradient tolerance.
- Four more CUTEst problems are available. For
  [`msqrtbls()`](https://jlmelville.github.io/funconstrain/reference/msqrtbls.md)
  choose a perfect square of at least nine parameters, for
  [`broydn7d()`](https://jlmelville.github.io/funconstrain/reference/broydn7d.md)
  an even number and for
  [`dixmaanl()`](https://jlmelville.github.io/funconstrain/reference/dixmaanl.md)
  a multiple of three. Their defaults are 100, 100 and 90, respectively.
  [`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md)
  has 50 parameters.
- The CUTEst collection now includes
  [`himmelbb()`](https://jlmelville.github.io/funconstrain/reference/himmelbb.md),
  [`cosine()`](https://jlmelville.github.io/funconstrain/reference/cosine.md),
  [`tointgss()`](https://jlmelville.github.io/funconstrain/reference/tointgss.md),
  [`sinquad()`](https://jlmelville.github.io/funconstrain/reference/sinquad.md)
  and
  [`qing()`](https://jlmelville.github.io/funconstrain/reference/qing.md).
  HIMMELBB has two parameters. The other four accept a choice of
  dimension and default to 100 parameters.
- [`himmelbb()`](https://jlmelville.github.io/funconstrain/reference/himmelbb.md)
  includes the missing product-rule term in the published SIF element
  Hessian.
  [`sinquad()`](https://jlmelville.github.io/funconstrain/reference/sinquad.md)
  follows the historical SINQUAD definition with unsquared interior
  terms.

## funconstrain 0.2.0

- Use `funconstrain_catalog(collection = "cutest")` to discover
  [`dixon3dq()`](https://jlmelville.github.io/funconstrain/reference/dixon3dq.md),
  [`arwhead()`](https://jlmelville.github.io/funconstrain/reference/arwhead.md),
  [`bdqrtic()`](https://jlmelville.github.io/funconstrain/reference/bdqrtic.md),
  [`curly10()`](https://jlmelville.github.io/funconstrain/reference/curly10.md),
  [`curly20()`](https://jlmelville.github.io/funconstrain/reference/curly10.md),
  [`curly30()`](https://jlmelville.github.io/funconstrain/reference/curly10.md)
  and
  [`extrosnb()`](https://jlmelville.github.io/funconstrain/reference/extrosnb.md).
  These pure R problems default to 100 parameters. Choose a size by
  passing `n` to
  [`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
  with the exact problem name.
- The default catalogue (`collection = "mgh"`) and the numbered optimx
  interface retain the original 35 problems in paper order.
- All factories and
  [`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
  now return `hvp(par, v)` for Hessian-vector products.
  Variable-dimensional problems compute them without forming a dense
  Hessian.

## funconstrain 0.1.2

### Benchmark corrections

- The standard start for Brown and Dennis is now `c(25, 5, -5, -1)`, as
  in Algorithm 566. Use the previous start `c(25, 5, -5, 1)` explicitly
  to reproduce earlier comparisons.
- Gradients from `gr()` and `fg()` now label named parameters correctly
  for
  [`powell_bs()`](https://jlmelville.github.io/funconstrain/reference/powell_bs.md),
  [`brown_bs()`](https://jlmelville.github.io/funconstrain/reference/brown_bs.md),
  [`beale()`](https://jlmelville.github.io/funconstrain/reference/beale.md),
  [`helical()`](https://jlmelville.github.io/funconstrain/reference/helical.md),
  [`powell_s()`](https://jlmelville.github.io/funconstrain/reference/powell_s.md)
  and
  [`brown_al()`](https://jlmelville.github.io/funconstrain/reference/brown_al.md).
- Helical Valley gives consistent results for positive and negative zero
  on the y-axis.
- Gulf rejects zero scale. At zero distance with a negative exponent,
  the callbacks use the smooth limit for positive scale and reject
  negative scale.
- Meyer, Jennrich–Sampson, Powell badly scaled and Brown and Dennis have
  more precise stored solutions. The two rank-one linear examples now
  use closed-form solutions.
- The help for Brown almost-linear identifies the stationary point with
  objective value 1 as a saddle. The Jennrich–Sampson examples clarify
  that bounds are optional.

### Solver integration and performance

- [`fufnrun()`](https://jlmelville.github.io/funconstrain/reference/fufnrun.md)
  protects its input file and preserves an existing report if the run
  throws an error. Completed reports still include solver failures.
- [`disc_ie()`](https://jlmelville.github.io/funconstrain/reference/disc_ie.md)
  and
  [`chebyquad()`](https://jlmelville.github.io/funconstrain/reference/chebyquad.md)
  compute dense Hessians faster at their default dimensions. The
  Chebyquad calculation now stores an `m` by `n` Jacobian.

## funconstrain 0.1.1

### Bug fixes and minor improvements

- [`fufnrun()`](https://jlmelville.github.io/funconstrain/reference/fufnrun.md)
  now rejects malformed configurations before creating or overwriting
  the output file.
- Fixed integer-overflow errors with integer parameter vectors and in
  [`chebyquad()`](https://jlmelville.github.io/funconstrain/reference/chebyquad.md)
  for large `m`.
- Fixed the
  [`beale()`](https://jlmelville.github.io/funconstrain/reference/beale.md)
  Hessian when the second parameter is zero.
- Corrected
  [`gulf()`](https://jlmelville.github.io/funconstrain/reference/gulf.md)
  gradients and Hessians at zero-distance observations, including
  `m = 100`. Genuinely undefined derivatives now raise explicit errors.
- Improved performance of
  [`disc_ie()`](https://jlmelville.github.io/funconstrain/reference/disc_ie.md)
  gradients and combined callbacks, and
  [`brown_al()`](https://jlmelville.github.io/funconstrain/reference/brown_al.md)
  Hessians, especially at larger dimensions.
- Added
  [`funconstrain_catalog()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
  and
  [`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
  for ordered problem discovery and strict, solver-neutral resolution of
  concrete test configurations.
- Fixed gradient edge cases in
  [`brown_al()`](https://jlmelville.github.io/funconstrain/reference/brown_al.md)
  and
  [`helical()`](https://jlmelville.github.io/funconstrain/reference/helical.md).
- Corrected the standard starting points for
  [`disc_bv()`](https://jlmelville.github.io/funconstrain/reference/disc_bv.md)
  and
  [`disc_ie()`](https://jlmelville.github.io/funconstrain/reference/disc_ie.md).
- Improved dimension and input validation, including consistent errors
  where Hessians are undefined.
- Extended
  [`chebyquad()`](https://jlmelville.github.io/funconstrain/reference/chebyquad.md)
  to support the full `m >= n` problem family while retaining `m = n`
  when `m` is omitted.
- Updated the mize integration harness and article for mize 0.3.0 from
  CRAN; release installs no longer need GitHub commit metadata.
- Removed the duplicate `"L-BFGS-B"` entry from the optimizer methods
  returned by
  [`fufn()`](https://jlmelville.github.io/funconstrain/reference/fufn.md).
- [`fufn()`](https://jlmelville.github.io/funconstrain/reference/fufn.md)
  now rejects malformed, non-whole, and out-of-range problem numbers
  with clear validation errors.
- Documentation has been clarified for problems with configurable
  dimensions and the reported minima.

## funconstrain 0.1.0

### Bug fixes and minor improvements

- Big spring (summer) clean to bring repo up to some modern standards.
- Fixed narrow Hessian edge cases in
  [`bard()`](https://jlmelville.github.io/funconstrain/reference/bard.md),
  [`meyer()`](https://jlmelville.github.io/funconstrain/reference/meyer.md),
  and
  [`kow_osb()`](https://jlmelville.github.io/funconstrain/reference/kow_osb.md).
- Removed a duplicate Hessian assignment in
  [`rosen()`](https://jlmelville.github.io/funconstrain/reference/rosen.md).
- Improved documentation and tests.

## funconstrain 0.0.0.9004 and earlier:

### 2024-04-09

- Added `inst/doc/Examples/` with a program to apply `optimx` solvers to
  functions from funconstrain.
- Added `optimx` to `Suggests` in `DESCRIPTION`.
- Compacted the example `RunFunconstrainTests.Rmd` output with
  `tools::compactPDF("RunFunconstrainTests.pdf", gs_quality = "ebook")`.

### 2022-11-24

- Added `fmin` and `xmin` to each result to give an example solution for
  each problem. Some problems have variable dimensions and inputs, or
  may have multiple minima.

### 2022-05-19

- Added a `he()` function to each case to provide the Hessian at given
  parameters. Thank you to [John C. Nash](https://github.com/nashjc) for
  the contribution.
