# funconstrain (development version)

- `mannel()` provides a piecewise quadratic with a continuous gradient
  and jumps in curvature. Choose the paper's start or `start = "sine"`.
- `spd_quadratic()` lets you vary the condition number, eigenvalue
  spacing, rotation and starting gradient of a positive-definite quadratic.
- `nonlinear_springs()` and `psd_factorization()` provide known solutions,
  direct Hessian-vector products and `quality(par)` to check what an
  optimizer recovered. Choose `target = "rough"` in the spring problem
  to alternate the signs of the smooth solution while keeping the same
  seeded start. Call these constructors directly outside the catalogues.
- `linfun_r1()` and `linfun_r1z()` now lose less precision when large
  terms in the weighted sum cancel. This can change when an optimizer
  meets its gradient tolerance.
- Four more CUTEst problems are available. For `msqrtbls()` choose a
  perfect square of at least nine parameters, for `broydn7d()` an even
  number and for `dixmaanl()` a multiple of three. Their defaults are
  100, 100 and 90, respectively. `tointgor()` has 50 parameters.
- The CUTEst collection now includes `himmelbb()`, `cosine()`, `tointgss()`,
  `sinquad()` and `qing()`. HIMMELBB has two parameters. The other four
  accept a choice of dimension and default to 100 parameters.
- `himmelbb()` includes the missing product-rule term in the published
  SIF element Hessian. `sinquad()` follows the historical SINQUAD definition
  with unsquared interior terms.

# funconstrain 0.2.0

- Use `funconstrain_catalog(collection = "cutest")` to discover `dixon3dq()`,
  `arwhead()`, `bdqrtic()`, `curly10()`, `curly20()`, `curly30()` and
  `extrosnb()`. These pure R problems default to 100 parameters. Choose a
  size by passing `n` to `funconstrain_problem()` with the exact problem name.
- The default catalogue (`collection = "mgh"`) and the numbered optimx
  interface retain the original 35 problems in paper order.
- All factories and `funconstrain_problem()` now return `hvp(par, v)` for
  Hessian-vector products. Variable-dimensional problems compute them
  without forming a dense Hessian.

# funconstrain 0.1.2

## Benchmark corrections

- The standard start for Brown and Dennis is now `c(25, 5, -5, -1)`, as in
  Algorithm 566. Use the previous start `c(25, 5, -5, 1)` explicitly to
  reproduce earlier comparisons.
- Gradients from `gr()` and `fg()` now label named parameters correctly for
  `powell_bs()`, `brown_bs()`, `beale()`, `helical()`, `powell_s()` and
  `brown_al()`.
- Helical Valley gives consistent results for positive and negative zero on
  the y-axis.
- Gulf rejects zero scale. At zero distance with a negative exponent, the
  callbacks use the smooth limit for positive scale and reject negative scale.
- Meyer, Jennrich–Sampson, Powell badly scaled and Brown and Dennis have more
  precise stored solutions. The two rank-one linear examples now use
  closed-form solutions.
- The help for Brown almost-linear identifies the stationary point with
  objective value 1 as a saddle. The Jennrich–Sampson examples clarify that
  bounds are optional.

## Solver integration and performance

- `fufnrun()` protects its input file and preserves an existing report if
  the run throws an error. Completed reports still include solver failures.
- `disc_ie()` and `chebyquad()` compute dense Hessians faster at their default
  dimensions. The Chebyquad calculation now stores an `m` by `n` Jacobian.

# funconstrain 0.1.1

## Bug fixes and minor improvements

- `fufnrun()` now rejects malformed configurations before creating or overwriting the output file.
- Fixed integer-overflow errors with integer parameter vectors and in `chebyquad()` for large `m`.
- Fixed the `beale()` Hessian when the second parameter is zero.
- Corrected `gulf()` gradients and Hessians at zero-distance observations, including `m = 100`.
  Genuinely undefined derivatives now raise explicit errors.
- Improved performance of `disc_ie()` gradients and combined callbacks, and `brown_al()` Hessians,
  especially at larger dimensions.
- Added `funconstrain_catalog()` and `funconstrain_problem()` for ordered problem discovery and
  strict, solver-neutral resolution of concrete test configurations.
- Fixed gradient edge cases in `brown_al()` and `helical()`.
- Corrected the standard starting points for `disc_bv()` and `disc_ie()`.
- Improved dimension and input validation, including consistent errors where Hessians are undefined.
- Extended `chebyquad()` to support the full `m >= n` problem family while retaining `m = n` when
  `m` is omitted.
- Updated the mize integration harness and article for mize 0.3.0 from CRAN; release installs no
  longer need GitHub commit metadata.
- Removed the duplicate `"L-BFGS-B"` entry from the optimizer methods returned by `fufn()`.
- `fufn()` now rejects malformed, non-whole, and out-of-range problem numbers with clear validation
  errors.
- Documentation has been clarified for problems with configurable dimensions and the reported
  minima.

# funconstrain 0.1.0

## Bug fixes and minor improvements

- Big spring (summer) clean to bring repo up to some modern standards.
- Fixed narrow Hessian edge cases in `bard()`, `meyer()`, and `kow_osb()`.
- Removed a duplicate Hessian assignment in `rosen()`.
- Improved documentation and tests.

# funconstrain 0.0.0.9004 and earlier:

## 2024-04-09

- Added `inst/doc/Examples/` with a program to apply `optimx` solvers to functions from
  funconstrain.
- Added `optimx` to `Suggests` in `DESCRIPTION`.
- Compacted the example `RunFunconstrainTests.Rmd` output with
  `tools::compactPDF("RunFunconstrainTests.pdf", gs_quality = "ebook")`.

## 2022-11-24

- Added `fmin` and `xmin` to each result to give an example solution for each problem. Some problems
  have variable dimensions and inputs, or may have multiple minima.

## 2022-05-19

- Added a `he()` function to each case to provide the Hessian at given parameters. Thank you to
  [John C. Nash](https://github.com/nashjc) for the contribution.
