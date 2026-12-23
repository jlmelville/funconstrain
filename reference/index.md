# Package index

## Discover and run problems

Find a problem, construct its callbacks, or run the optimx interface.

- [`funconstrain_catalog()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
  [`funconstrain_problem()`](https://jlmelville.github.io/funconstrain/reference/funconstrain_catalog.md)
  : Discover funconstrain test problems
- [`fufn()`](https://jlmelville.github.io/funconstrain/reference/fufn.md)
  : Test Function Data for use with Optimx
- [`fufnrun()`](https://jlmelville.github.io/funconstrain/reference/fufnrun.md)
  : Run Optimx Using RFO Data

## Manufactured problems

Construct a problem with a known solution and measure its recovery.

- [`nonlinear_springs()`](https://jlmelville.github.io/funconstrain/reference/nonlinear_springs.md)
  : Manufactured Nonlinear Springs Problem
- [`psd_factorization()`](https://jlmelville.github.io/funconstrain/reference/psd_factorization.md)
  : Symmetric Positive Semidefinite Factorization Problem
- [`mannel()`](https://jlmelville.github.io/funconstrain/reference/mannel.md)
  : Mannel's Piecewise Quadratic Problem
- [`spd_quadratic()`](https://jlmelville.github.io/funconstrain/reference/spd_quadratic.md)
  : Positive-Definite Quadratic Problem

## Selected CUTEst problems

Pure R implementations with analytic derivatives and Hessian-vector
products.

- [`dixon3dq()`](https://jlmelville.github.io/funconstrain/reference/dixon3dq.md)
  : DIXON3DQ quadratic
- [`arwhead()`](https://jlmelville.github.io/funconstrain/reference/arwhead.md)
  : ARWHEAD quartic
- [`bdqrtic()`](https://jlmelville.github.io/funconstrain/reference/bdqrtic.md)
  : BDQRTIC banded quartic
- [`curly10()`](https://jlmelville.github.io/funconstrain/reference/curly10.md)
  [`curly20()`](https://jlmelville.github.io/funconstrain/reference/curly10.md)
  [`curly30()`](https://jlmelville.github.io/funconstrain/reference/curly10.md)
  : CURLY10, CURLY20 and CURLY30 quartics
- [`extrosnb()`](https://jlmelville.github.io/funconstrain/reference/extrosnb.md)
  : EXTROSNB nonseparable Rosenbrock function
- [`himmelbb()`](https://jlmelville.github.io/funconstrain/reference/himmelbb.md)
  : HIMMELBB two-variable function
- [`cosine()`](https://jlmelville.github.io/funconstrain/reference/cosine.md)
  : COSINE function
- [`tointgss()`](https://jlmelville.github.io/funconstrain/reference/tointgss.md)
  : Toint's Gaussian function
- [`sinquad()`](https://jlmelville.github.io/funconstrain/reference/sinquad.md)
  : SINQUAD function
- [`qing()`](https://jlmelville.github.io/funconstrain/reference/qing.md)
  : Qing function
- [`msqrtbls()`](https://jlmelville.github.io/funconstrain/reference/msqrtbls.md)
  : Dense matrix square root by least squares
- [`tointgor()`](https://jlmelville.github.io/funconstrain/reference/tointgor.md)
  : Toint's operations research problem
- [`broydn7d()`](https://jlmelville.github.io/funconstrain/reference/broydn7d.md)
  : Seven-diagonal Broyden function
- [`dixmaanl()`](https://jlmelville.github.io/funconstrain/reference/dixmaanl.md)
  : Dixon-Maany function, version L

## MGH problems with fixed parameter dimension

Test problems with a fixed number of parameters; some allow a variable
number of residuals.

- [`rosen()`](https://jlmelville.github.io/funconstrain/reference/rosen.md)
  : Rosenbrock Function
- [`freud_roth()`](https://jlmelville.github.io/funconstrain/reference/freud_roth.md)
  : Freudenstein and Roth Function
- [`powell_bs()`](https://jlmelville.github.io/funconstrain/reference/powell_bs.md)
  : Powell Badly Scaled Function
- [`brown_bs()`](https://jlmelville.github.io/funconstrain/reference/brown_bs.md)
  : Brown Badly Scaled Function
- [`beale()`](https://jlmelville.github.io/funconstrain/reference/beale.md)
  : Beale Function
- [`jenn_samp()`](https://jlmelville.github.io/funconstrain/reference/jenn_samp.md)
  : Jennrich and Sampson Function
- [`helical()`](https://jlmelville.github.io/funconstrain/reference/helical.md)
  : Helical Valley Function
- [`bard()`](https://jlmelville.github.io/funconstrain/reference/bard.md)
  : Bard Function
- [`gauss()`](https://jlmelville.github.io/funconstrain/reference/gauss.md)
  : Gaussian Function
- [`meyer()`](https://jlmelville.github.io/funconstrain/reference/meyer.md)
  : Meyer Function
- [`gulf()`](https://jlmelville.github.io/funconstrain/reference/gulf.md)
  : Gulf Research and Development Function
- [`box_3d()`](https://jlmelville.github.io/funconstrain/reference/box_3d.md)
  : Box Three-Dimensional Function
- [`powell_s()`](https://jlmelville.github.io/funconstrain/reference/powell_s.md)
  : Powell Singular Function
- [`wood()`](https://jlmelville.github.io/funconstrain/reference/wood.md)
  : Wood Function
- [`kow_osb()`](https://jlmelville.github.io/funconstrain/reference/kow_osb.md)
  : Kowalik and Osborne Function
- [`brown_den()`](https://jlmelville.github.io/funconstrain/reference/brown_den.md)
  : Brown and Dennis Function
- [`osborne_1()`](https://jlmelville.github.io/funconstrain/reference/osborne_1.md)
  : Osborne 1 Function
- [`biggs_exp6()`](https://jlmelville.github.io/funconstrain/reference/biggs_exp6.md)
  : Biggs EXP6 Function
- [`osborne_2()`](https://jlmelville.github.io/funconstrain/reference/osborne_2.md)
  : Osborne 2 Function

## MGH problems with variable parameter dimension

Problems whose parameter dimension can be selected within documented
bounds.

- [`watson()`](https://jlmelville.github.io/funconstrain/reference/watson.md)
  : Watson Function
- [`ex_rosen()`](https://jlmelville.github.io/funconstrain/reference/ex_rosen.md)
  : Extended Rosenbrock Function
- [`ex_powell()`](https://jlmelville.github.io/funconstrain/reference/ex_powell.md)
  : Extended Powell Function
- [`penalty_1()`](https://jlmelville.github.io/funconstrain/reference/penalty_1.md)
  : Penalty Function I
- [`penalty_2()`](https://jlmelville.github.io/funconstrain/reference/penalty_2.md)
  : Penalty Function II
- [`var_dim()`](https://jlmelville.github.io/funconstrain/reference/var_dim.md)
  : Variably Dimensioned Function
- [`trigon()`](https://jlmelville.github.io/funconstrain/reference/trigon.md)
  : Trigonometric Function
- [`brown_al()`](https://jlmelville.github.io/funconstrain/reference/brown_al.md)
  : Brown Almost-Linear Function
- [`disc_bv()`](https://jlmelville.github.io/funconstrain/reference/disc_bv.md)
  : Discrete Boundary Value Function
- [`disc_ie()`](https://jlmelville.github.io/funconstrain/reference/disc_ie.md)
  : Discrete Integral Equation Function
- [`broyden_tri()`](https://jlmelville.github.io/funconstrain/reference/broyden_tri.md)
  : Broyden Tridiagonal Function
- [`broyden_band()`](https://jlmelville.github.io/funconstrain/reference/broyden_band.md)
  : Broyden Banded Function
- [`linfun_fr()`](https://jlmelville.github.io/funconstrain/reference/linfun_fr.md)
  : Linear Function - Full Rank
- [`linfun_r1()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1.md)
  : Linear Function - Rank 1
- [`linfun_r1z()`](https://jlmelville.github.io/funconstrain/reference/linfun_r1z.md)
  : Linear Function - Rank 1 with Zero Columns and Rows
- [`chebyquad()`](https://jlmelville.github.io/funconstrain/reference/chebyquad.md)
  : Chebyquad Function

## Package overview

- [`funconstrain-package`](https://jlmelville.github.io/funconstrain/reference/funconstrain.md)
  [`funconstrain`](https://jlmelville.github.io/funconstrain/reference/funconstrain.md)
  : funconstrain: Test functions for unconstrained minimization.
