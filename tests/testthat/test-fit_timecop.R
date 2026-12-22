test_that("fit_timecop returns timecop_fit object", {
  sim <- make_test_sim()
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))
  results <- fit_timecop(obj)

  expect_s3_class(results, "timecop_fit")
  expect_type(results, "list")
  expect_length(results, 3)
  expect_true(is.matrix(results$estimates))
  expect_true(is.matrix(results$se))
  expect_s4_class(results$obj, "timecop")
})

test_that("SE = FALSE keeps the estimates and returns an estimates-only summary", {
  obj <- timecop(timecop_example, list("Bernoulli", "Bernoulli"),
                 pd_approx = TRUE)
  fit <- fit_timecop(obj, SE = FALSE)
  with_se <- fit_timecop(obj, SE = TRUE)
  expect_identical(fit$estimates, with_se$estimates)
  expect_true(is.matrix(with_se$se))
  expect_s3_class(fit, "timecop_fit")
  expect_named(fit, c("estimates", "se", "obj"))
  expect_null(fit$se)
  expect_identical(fit$obj, obj)
  expect_identical(fit$estimates, fit_var(obj@gamma_hat, obj@Gamma_hat, obj@d))

  s <- summary(fit)
  for (i in seq_len(obj@d)) {
    expect_identical(colnames(s$coefficients[[i]]), "Estimate")
    expect_equal(unname(s$coefficients[[i]][, 1]), unname(fit$estimates[i, ]))
  }
  expect_false(any(grepl("standard errors|p-values", capture.output(print(fit)))))
  expect_output(print(s), "Estimate")
})

test_that("SE = FALSE skips se_var entirely", {
  skip_if_not_installed("testthat", minimum_version = "3.1.7")
  local_mocked_bindings(se_var = function(...) stop("Unexpected call to se_var"))
  obj <- timecop(timecop_example, list("Bernoulli", "Bernoulli"))
  expect_null(fit_timecop(obj, SE = FALSE)$se)
})

test_that("fit_timecop requires SE to be a single non-missing logical value", {
  obj <- timecop(timecop_example, list("Bernoulli", "Bernoulli"))
  for (invalid in list(NA, 0, "FALSE", logical(), c(TRUE, FALSE))) {
    expect_error(fit_timecop(obj, SE = invalid), "'SE' must be TRUE or FALSE")
  }
})

test_that("estimates are finite", {
  sim <- make_test_sim()
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))
  results <- fit_timecop(obj)

  expect_true(all(is.finite(results$estimates)))
})

test_that("standard errors are positive", {
  sim <- make_test_sim()
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))
  results <- fit_timecop(obj)

  expect_true(all(results$se > 0))
})

test_that("summary produces coefficient tables", {
  sim <- make_test_sim()
  obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))
  results <- fit_timecop(obj)
  s <- summary(results)

  expect_s3_class(s, "summary.timecop_fit")
  expect_length(s$coefficients, 2)
  expect_equal(ncol(s$coefficients[[1]]), 4)
  expect_equal(nrow(s$coefficients[[1]]), 2)
  expect_true(all(s$coefficients[[1]][, "Pr(>|z|)"] >= 0))
  expect_true(all(s$coefficients[[1]][, "Pr(>|z|)"] <= 1))
})
