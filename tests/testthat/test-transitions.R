test_that("no transitions and a zero transition matrix give identical results", {
  m_none <- spec_rescomp(spnum = 2, totaltime = 50)
  m_zero <- spec_rescomp(spnum = 2, totaltime = 50, transitions = matrix(0, 2, 2))
  expect_equal(sim_rescomp(m_none)[[1]], sim_rescomp(m_zero)[[1]])
})

test_that("density-dependent transitions conserve total consumer density", {
  m <- spec_rescomp(
    spnum = 3,
    funcresp = funcresp_type1(crmatrix(0)),
    mort = 0,
    transitions = crmatrix(
      0, 0.1, 0.05,
      0.02, 0, 0,
      0, 0.3, 0
    ),
    cinit = c(10, 5, 1),
    totaltime = 20
  )
  out <- sim_rescomp(m)[[1]]
  totals <- rowSums(out[, 2:4])
  expect_equal(totals, rep(16, length(totals)), tolerance = 1e-6)
  # Densities should have actually changed.
  expect_false(isTRUE(all.equal(out[nrow(out), 2:4], c(10, 5, 1), check.attributes = FALSE)))
})

test_that("density-dependent transitions match the analytical solution", {
  # One-way transition 1 -> 2 at rate r, no growth or death: N1(t) = N1(0) * exp(-r t).
  r <- 0.1
  m <- spec_rescomp(
    spnum = 2,
    funcresp = funcresp_type1(crmatrix(0)),
    mort = 0,
    transitions = crmatrix(0, r, 0, 0),
    cinit = c(10, 0),
    totaltime = 10
  )
  out <- sim_rescomp(m)[[1]]
  expect_equal(unname(out[, 2]), 10 * exp(-r * out[, 1]), tolerance = 1e-5)
})

test_that("growth-dependent transitions redistribute births only", {
  # Constant per-capita birth rate b (type 1, constant resource), no death.
  # With mutation probability u from 1 -> 2: N1(t) = N1(0) exp(b (1 - u) t).
  b <- 0.1
  u <- 0.2
  m <- spec_rescomp(
    spnum = 2,
    funcresp = funcresp_type1(crmatrix(b)),
    quota = crmatrix(0),
    ressupply = ressupply_constant(0),
    mort = 0,
    transitions = crmatrix(0, u, 0, 0),
    transition_type = "growth",
    cinit = c(1, 0),
    rinit = 1,
    totaltime = 10
  )
  out <- sim_rescomp(m)[[1]]
  expect_equal(unname(out[, 2]), exp(b * (1 - u) * out[, 1]), tolerance = 1e-5)
  # Total density grows at the unmutated birth rate.
  expect_equal(unname(out[, 2] + out[, 3]), exp(b * out[, 1]), tolerance = 1e-5)
})

test_that("growth-dependent transitions use gross, not net, growth", {
  # Births are zero, so no transitions should occur, despite mortality.
  m <- spec_rescomp(
    spnum = 2,
    funcresp = funcresp_type1(crmatrix(0)),
    mort = 0.1,
    transitions = crmatrix(0, 0.5, 0, 0),
    transition_type = "growth",
    cinit = c(10, 0),
    totaltime = 10
  )
  out <- sim_rescomp(m)[[1]]
  expect_true(all(out[, 3] == 0))
})

test_that("transitions can be time-dependent", {
  m <- spec_rescomp(
    spnum = 2,
    funcresp = funcresp_type1(crmatrix(0)),
    mort = 0,
    transitions = rescomp_coefs_lerp(
      crmatrix(0, 0, 0, 0),
      crmatrix(0, 0.2, 0, 0),
      param_name = "stress"
    ),
    params = list(stress = rescomp_param_square(period = 10, offset = 5)),
    cinit = c(10, 0),
    totaltime = 10
  )
  out <- sim_rescomp(m)[[1]]
  # Stress is off for t < 5, so no transitions occur.
  expect_true(all(out[out[, 1] < 4.9, 3] == 0))
  expect_gt(out[nrow(out), 3], 0)
})

test_that("invalid transition matrices are rejected", {
  expect_error(spec_rescomp(spnum = 2, transitions = matrix(0, 3, 3)), "rows")
  expect_error(spec_rescomp(spnum = 2, transitions = crmatrix(0.1, 0.1, 0, 0)), "diagonal")
  expect_error(spec_rescomp(spnum = 2, transitions = crmatrix(0, -0.1, 0, 0)), "non-negative")
  expect_error(
    spec_rescomp(spnum = 3, transitions = crmatrix(0, 0.6, 0.6, 0, 0, 0, 0, 0, 0), transition_type = "growth"),
    "sum to at most 1"
  )
  expect_no_error(spec_rescomp(spnum = 3, transitions = crmatrix(0, 0.6, 0.6, 0, 0, 0, 0, 0, 0)))
  expect_error(spec_rescomp(transition_type = "foo"))
})
