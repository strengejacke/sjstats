test_that("t_test reports both measurements and the difference for complete pairs", {
  dat <- data.frame(before = c(2, 5, 9, NA, 6, 11), after = c(4, 6, 7, 20, NA, 4))
  keep <- stats::complete.cases(dat)
  reference <- stats::t.test(dat$before, dat$after, paired = TRUE, alternative = "greater")
  fit <- t_test(dat, c("before", "after"), paired = TRUE, alternative = "greater", details = TRUE)
  details <- attr(fit, "details")

  expect_identical(details$sample, c("before", "after", "Difference"))
  expect_identical(details$n, rep(sum(keep), 3))
  expect_equal(details$mean, c(colMeans(dat[keep, ]), unname(reference$estimate)), ignore_attr = TRUE)
  difference <- dat$before[keep] - dat$after[keep]
  expect_equal(details$sd, c(vapply(dat[keep, ], stats::sd, numeric(1)), stats::sd(difference)), ignore_attr = TRUE)
  expect_equal(details$se[3], reference$stderr, tolerance = 1e-10)
  expect_identical(unlist(details[3, c("CI_low", "CI_high")], use.names = FALSE), as.numeric(reference$conf.int))
  first_interval <- stats::t.test(dat$before[keep])$conf.int
  expect_equal(
    unlist(details[1, c("CI_low", "CI_high")], use.names = FALSE),
    as.numeric(first_interval),
    tolerance = 1e-10
  )
  expect_equal(fit$statistic, unname(reference$statistic), tolerance = 1e-10)
  expect_equal(fit$df, unname(reference$parameter), tolerance = 1e-10)
  expect_equal(fit$p, reference$p.value, tolerance = 1e-10)
  expect_output(print(fit), "Difference")

  large_values <- dat[-1, ] + 1e14
  reference <- stats::t.test(large_values$before, large_values$after, paired = TRUE)
  fit <- t_test(large_values, c("before", "after"), paired = TRUE, details = TRUE)
  expect_identical(attr(fit, "details")$mean[3], unname(reference$estimate))
})

test_that("t_test details match the equal-variance test in issue 52", {
  data(efc)
  dat <- efc
  reference <- stats::t.test(c82cop1 ~ e16sex, data = dat, var.equal = TRUE)
  fit <- t_test(dat, "c82cop1", by = "e16sex", var.equal = TRUE, details = TRUE)
  details <- attr(fit, "details")

  keep <- stats::complete.cases(dat[c("c82cop1", "e16sex")])
  expect_equal(fit$statistic, unname(reference$statistic), tolerance = 1e-10)
  expect_equal(fit$df, unname(reference$parameter), tolerance = 1e-10)
  expect_equal(fit$p, reference$p.value, tolerance = 1e-10)
  expect_identical(details$n[1:2], as.integer(table(dat$e16sex[keep])))
  expect_equal(details$mean[1:2], unname(reference$estimate), tolerance = 1e-10)
  expect_equal(
    unlist(details[3, c("CI_low", "CI_high")], use.names = FALSE),
    as.numeric(reference$conf.int),
    tolerance = 1e-10
  )
  expect_null(attr(t_test(dat, "c82cop1", by = "e16sex"), "details"))
})

test_that("weighted t_test details use the standard error and df of the test", {
  dat <- data.frame(
    y = c(2, 5, 7, 9, 3, 4, 8, 10, 14), g = rep(c("a", "b"), c(4, 5)),
    w = c(2, 1, 4, 3, 1, 2, 1, 4, 5), stringsAsFactors = FALSE
  )
  wmean <- vapply(split(dat, dat$g), function(x) stats::weighted.mean(x$y, x$w), numeric(1))
  sds <- vapply(split(dat, dat$g), function(x) datawizard::weighted_sd(x$y, x$w), numeric(1))
  counts <- as.integer(table(dat$g))
  pooled <- sum((counts - 1) * sds^2) / (sum(counts) - 2)
  se <- sqrt(pooled * sum(1 / counts))

  fit <- t_test(dat, "y", by = "g", weights = "w", var.equal = TRUE, details = TRUE)
  details <- attr(fit, "details")
  expect_equal(fit$df, sum(counts) - 2, tolerance = 1e-10)
  expect_equal(fit$statistic, -unname(diff(wmean)) / se, tolerance = 1e-10)
  expect_equal(details$mean[1:2], unname(wmean), tolerance = 1e-10)
  expect_equal(details$sd[1:2], unname(sds), tolerance = 1e-10)
  expect_identical(details$n[1:2], counts)
  expect_equal(details$se[3], se, tolerance = 1e-10)
  expected_ci <- -unname(diff(wmean)) + c(-1, 1) * stats::qt(0.975, fit$df) * se
  expect_equal(unlist(details[3, c("CI_low", "CI_high")], use.names = FALSE), expected_ci, tolerance = 1e-10)
  baseline <- t_test(dat, "y", by = "g", weights = "w")
  welch <- t_test(dat, "y", by = "g", weights = "w", details = TRUE)
  attr(welch, "details") <- NULL
  expect_identical(welch, baseline)
})

test_that("t_test details retain weighted pairs and one-sided confidence intervals", {
  dat <- data.frame(before = c(2, 5, 9, NA, 6, 11), after = c(4, 6, 7, 20, NA, 4), w = c(3, 1, 4, 2, 3, 5))
  keep <- stats::complete.cases(dat)
  delta <- dat$before[keep] - dat$after[keep]
  weights <- dat$w[keep]
  se <- datawizard::weighted_sd(delta, weights) / sqrt(length(delta))
  mean_diff <- stats::weighted.mean(delta, weights)
  upper <- mean_diff + stats::qt(0.95, length(delta) - 1) * se
  fit <- t_test(dat, c("before", "after"), paired = TRUE, weights = "w", alternative = "less", details = TRUE)
  details <- attr(fit, "details")

  expected_means <- vapply(dat[keep, c("before", "after")], stats::weighted.mean, numeric(1), w = weights)
  expect_identical(details$n, rep(sum(keep), 3))
  expect_equal(details$mean[1:2], unname(expected_means), tolerance = 1e-10)
  expect_equal(details$mean[3], mean_diff, tolerance = 1e-10)
  expect_equal(details$se[3], se, tolerance = 1e-10)
  expect_identical(details$CI_low[3], -Inf)
  expect_equal(details$CI_high[3], upper, tolerance = 1e-10)
  expect_equal(fit$p, stats::pt(mean_diff / se, length(delta) - 1), tolerance = 1e-10)

  observed <- dat$before[!is.na(dat$before)]
  reference <- stats::t.test(observed, alternative = "less")
  one_sample <- attr(t_test(dat, "before", alternative = "less", details = TRUE), "details")
  expect_identical(one_sample$n, length(observed))
  expect_identical(unlist(one_sample[c("CI_low", "CI_high")], use.names = FALSE), as.numeric(reference$conf.int))
})
