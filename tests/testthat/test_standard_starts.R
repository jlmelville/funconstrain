# Netlib Algorithm 566 (https://netlib.org/toms/566.gz), double precision.
# INITPT with factor 1 at the package's default dimensions, paired with
# OBJFCN or the sum of squared SSQFCN / VECFCN residuals. Repeated entries
# and regular grids are written as formulas to keep the vectors readable.
test_that("standard starts and their objective values agree with Algorithm 566", {
  grid <- (1:35) / 36
  start <- function(x, f, f_tol = 1e-12) {
    list(x = x, f = f, f_tol = f_tol)
  }
  cases <- list(
    rosen = start(c(-1.2, 1), 24.2),
    freud_roth = start(c(0.5, -2), 400.5),
    powell_bs = start(c(0, 1), 1.1352617173483783),
    brown_bs = start(c(1, 1), 999998000003),
    beale = start(c(1, 1), 14.203125),
    jenn_samp = start(c(0.3, 0.4), 4171.3061619604923),
    helical = start(c(-1, 0, 0), 2500),
    bard = start(c(1, 1, 1), 41.681695861678008),
    gauss = start(c(0.4, 1, 0), 3.8881069911668847e-6),
    meyer = start(c(0.02, 4000, 250), 1693607809.4361455),
    gulf = start(c(5, 2.5, 0.15), 12.110705825569489),
    box_3d = start(c(0, 10, 20), 1164.1191707345934),
    powell_s = start(c(3, -1, 0, 1), 215),
    wood = start(c(-3, -1, -3, -1), 19192),
    kow_osb = start(c(0.25, 0.39, 0.415, 0.39), 0.00531317227210854),
    brown_den = start(c(25, 5, -5, -1), 7926693.336997432),
    osborne_1 = start(c(0.5, 1.5, -1, 0.01, 0.02), 0.8790262935446405),
    biggs_exp6 = start(c(1, 2, 1, 1, 1, 1), 0.7790700756559702),
    osborne_2 = start(
      c(1.3, 0.65, 0.65, 0.7, 0.6, 3, 5, 7, 2, 4.5, 5.5),
      2.093419514212065
    ),
    watson = start(rep(0, 6), 30),
    ex_rosen = start(rep(c(-1.2, 1), 4), 96.8),
    ex_powell = start(rep(c(3, -1, 0, 1), 5), 1075),
    penalty_1 = start(1:25, 30522862.6115),
    penalty_2 = start(rep(0.5, 25), 6440.173705011648),
    var_dim = start(1 - (1:30) / 30, 9866553758.867443),
    # Subtracting the cosine sum from 30 amplifies rounding differences
    # between summation methods to about 4e-12 relative error in f.
    trigon = start(rep(1 / 30, 30), 0.002638451935414307, f_tol = 1e-11),
    brown_al = start(rep(0.5, 30), 6968.249999998137),
    disc_bv = start(grid * (grid - 1), 2.608691069991344e-5),
    disc_ie = start(grid * (grid - 1), 0.2045277321300974),
    broyden_tri = start(rep(-1, 40), 51),
    broyden_band = start(rep(-1, 40), 1440),
    linfun_fr = start(rep(1, 45), 235),
    linfun_r1 = start(rep(1, 45), 362438525350),
    linfun_r1z = start(rep(1, 45), 311569871251),
    chebyquad = start((1:50) / 51, 0.01394836159928867)
  )
  expect_setequal(names(cases), funconstrain_catalog()$name)
  for (name in names(cases)) {
    problem <- funconstrain_problem(name)
    expected <- cases[[name]]
    expect_equal(problem$x0, expected$x, tolerance = 1e-14, info = name)
    expect_equal(
      problem$fn(problem$x0),
      expected$f,
      tolerance = expected$f_tol,
      info = name
    )
  }
})
