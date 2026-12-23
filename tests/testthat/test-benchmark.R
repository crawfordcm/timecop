# Golden-file regression tests: lock in point estimates and standard errors.
# Estimates use tolerance 1e-6; SEs use 1e-5 to tolerate cross-platform
# floating-point variation in the numerical Jacobian computation.

test_that("Bernoulli estimates and SEs are unchanged (timecop_example)", {
  obj <- timecop(data = timecop_example, family = list("Bernoulli", "Bernoulli"))
  fit <- fit_timecop(obj)

  expected_est <- matrix(
    c(0.1890927, 0.2805873, 0.2816084, 0.4334893),
    nrow = 2, ncol = 2
  )
  expected_se <- matrix(
    c(0.11056956, 0.10584986, 0.10814245, 0.09519562),
    nrow = 2, ncol = 2
  )

  expect_equal(fit$estimates, expected_est, tolerance = 1e-6)
  expect_equal(fit$se,        expected_se,  tolerance = 1e-5)
})

test_that("Poisson estimates and SEs are unchanged (seed 42)", {
  set.seed(42)
  sim <- latent_var_sim(
    d = 2, n = 200, p = 1,
    param   = list(3, 5),
    phi_lv  = matrix(c(0.3, 0.1, 0.1, 0.3), 2, 2),
    family  = list("Poisson", "Poisson")
  )
  obj <- timecop(data = t(sim$X_t), family = list("Poisson", "Poisson"))
  fit <- fit_timecop(obj)

  expected_est <- matrix(
    c(0.2154396, 0.1442337, 0.03062569, 0.34054859),
    nrow = 2, ncol = 2
  )
  expected_se <- matrix(
    c(0.09547755, 0.06411510, 0.05594088, 0.05933527),
    nrow = 2, ncol = 2
  )

  expect_equal(fit$estimates, expected_est, tolerance = 1e-6)
  expect_equal(fit$se,        expected_se,  tolerance = 1e-5)
})

test_that("Mixed Bernoulli+Gaussian estimates and SEs are unchanged (seed 7)", {
  set.seed(7)
  sim <- latent_var_sim(
    d = 2, n = 200, p = 1,
    param   = list(0.5, c(0, 1)),
    phi_lv  = matrix(c(0.4, 0.2, 0.2, 0.4), 2, 2),
    family  = list("Bernoulli", "Gaussian")
  )
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Gaussian"))
  fit <- fit_timecop(obj)

  expected_est <- matrix(
    c(0.5165779, 0.1992202, 0.09385076, 0.36556702),
    nrow = 2, ncol = 2
  )
  expected_se <- matrix(
    c(0.09477167, 0.08838036, 0.08798641, 0.08098833),
    nrow = 2, ncol = 2
  )

  expect_equal(fit$estimates, expected_est, tolerance = 1e-6)
  # NOTE: If this SE check fails, see the Gaussian time-index TODO in R/longrun_var.R.
  expect_equal(fit$se,        expected_se,  tolerance = 1e-5)
})

test_that("Mixed Bernoulli+Poisson estimates and SEs are unchanged (seed 99)", {
  set.seed(99)
  sim <- latent_var_sim(
    d = 2, n = 200, p = 1,
    param   = list(0.5, 3),
    phi_lv  = matrix(c(0.4, 0.2, 0.2, 0.4), 2, 2),
    family  = list("Bernoulli", "Poisson")
  )
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Poisson"))
  fit <- fit_timecop(obj)

  expected_est <- matrix(
    c(0.2599113, 0.1922599, 0.1640576, 0.3451767),
    nrow = 2, ncol = 2
  )
  expected_se <- matrix(
    c(0.10611482, 0.08337553, 0.09169984, 0.08036442),
    nrow = 2, ncol = 2
  )

  expect_equal(fit$estimates, expected_est, tolerance = 1e-6)
  expect_equal(fit$se,        expected_se,  tolerance = 1e-5)
})
