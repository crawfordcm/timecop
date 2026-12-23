test_that("se_var returns correct dimensions", {
  sim <- make_test_sim()
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))

  se <- timecop:::se_var(
    data = obj@data,
    gamma_hat = obj@gamma_hat,
    Gamma_hat = obj@Gamma_hat,
    cov_x_hat = obj@cov_x_hat,
    d = obj@d,
    p = obj@p,
    n = obj@n,
    family = obj@family,
    ordinal_levels = obj@ordinal_levels,
    marg_num = obj@marg_num,
    corr = obj@corr
  )

  expect_equal(dim(se), c(2, 2))
})

test_that("se_var returns positive finite values", {
  sim <- make_test_sim()
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))

  se <- timecop:::se_var(
    data = obj@data,
    gamma_hat = obj@gamma_hat,
    Gamma_hat = obj@Gamma_hat,
    cov_x_hat = obj@cov_x_hat,
    d = obj@d,
    p = obj@p,
    n = obj@n,
    family = obj@family,
    ordinal_levels = obj@ordinal_levels,
    marg_num = obj@marg_num,
    corr = obj@corr
  )

  expect_true(all(se > 0))
  expect_true(all(is.finite(se)))
})

test_that("se_var matches a direct calculation for a single ordinal variable", {
  set.seed(1)
  n <- 200
  family <- list("Ordinal")
  sim <- latent_var_sim(
    d = 1, n = n, p = 1,
    param = list(c(0.2, 0.5, 0.3)),
    phi_lv = matrix(0.5),
    family = family
  )
  obj <- timecop(data = t(sim$X_t), family = family, ordinal_levels = list(0:2))

  # With d = 1, phi_hat is the latent lag-1 covariance, a function of the two
  # free probabilities and the observed lag-1 covariance
  phi_fun <- function(v) {
    ell <- timecop:::latent_var_link_numderiv(
      d = 1, n = n,
      param_hat = list(c(v[1:2], 1 - sum(v[1:2]))),
      family = family,
      ordinal_levels = obj@ordinal_levels,
      corr = FALSE
    )
    timecop:::latent_var_invlink(array(v[3], c(1, 1, 1)), d = 1, p = 1, ell)[1]
  }

  probs <- as.vector(table(obj@data)) / n
  v_hat <- c(probs[1:2], obj@cov_x_hat[1, 1, 1])
  gradient <- numDeriv::grad(phi_fun, v_hat)

  # Moments 1-2 are the probabilities; moment 5 is x[t + 1] * x[t]
  Sigma <- timecop:::longrun_var(obj@data, 1, n, family, obj@ordinal_levels)
  Sigma <- Sigma[c(1, 2, 5), c(1, 2, 5)]
  expected <- sqrt(drop(t(gradient) %*% Sigma %*% gradient) / n)

  fit <- fit_timecop(obj)
  expect_equal(as.numeric(fit$estimates), phi_fun(v_hat), tolerance = 1e-6)
  expect_equal(as.numeric(fit$se), expected, tolerance = 1e-6)
})
