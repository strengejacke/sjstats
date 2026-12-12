test_that("negative binomial likelihood and score stay finite at extreme predictors", {
  y <- c(0, 3, 0, 3)
  eta <- rep(c(-1000, 1000), each = 2)
  log_theta <- log(2)

  expect_equal(
    sjstats_loglik(y, 2, eta),
    c(0, -3000 - log_theta, -2000 + 2 * log_theta, -2000 + 4 * log_theta)
  )
  expect_equal(
    sjstats_score(y, 2, eta),
    cbind(
      c(0, -5 / 12, log_theta - 999, log_theta - 999 + 13 / 12),
      c(0, 3, -2, -2)
    )
  )
})

test_that("svyglm.nb returns finite covariance for zero counts at very small exposures", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("survey")

  set.seed(88112)
  data <- data.frame(x = rep(0:1, each = 60), log_exposure = 0, weight = 1)
  data$y <- stats::rnbinom(nrow(data), size = 1.5, mu = exp(1 + 0.3 * data$x))
  zeros <- data.frame(x = 0:1, log_exposure = -1000, weight = 1, y = 0)
  design <- survey::svydesign(
    ids = ~1,
    weights = ~weight,
    data = rbind(data, zeros)
  )

  fit <- suppressWarnings(svyglm.nb(y ~ x + offset(log_exposure), design))
  ordinary_fit <- svyglm.nb(y ~ x, design[seq_len(nrow(data)), ])

  expect_equal(stats::coef(fit), stats::coef(ordinary_fit), tolerance = 1e-6)
  expect_true(all(is.finite(stats::vcov(fit))))
  expect_true(all(diag(stats::vcov(fit)) > 0))
})
