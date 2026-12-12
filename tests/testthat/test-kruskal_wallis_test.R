skip_if_not_installed("survey")
skip_if_not_installed("datawizard")

test_that("kruskal_wallis_test", {
  data(efc)
  set.seed(123)
  efc$weight <- abs(rnorm(nrow(efc), 1, 0.3))
  out1 <- kruskal_wallis_test(efc, "e17age", by = "c172code")
  out2 <- kruskal.test(e17age ~ c172code, data = efc)
  expect_equal(out1$Chi2, out2$statistic, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$p, out2$p.value, tolerance = 1e-4, ignore_attr = TRUE)
  expect_snapshot(print(out1))

  set.seed(123)
  wide_data <- data.frame(
    scale1 = runif(20),
    scale2 = runif(20),
    scale3 = runif(20)
  )
  long_data <- data.frame(
    scales = c(wide_data$scale1, wide_data$scale2, wide_data$scale3),
    groups = as.factor(rep(c("A", "B", "C"), each = 20)),
    stringsAsFactors = FALSE
  )
  out1 <- kruskal_wallis_test(wide_data, select = c("scale1", "scale2", "scale3"))
  out2 <- kruskal_wallis_test(long_data, select = "scales", by = "groups")
  out3 <- kruskal.test(scales ~ groups, data = long_data)
  expect_equal(out1$Chi2, out2$Chi2, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$Chi2, out3$statistic, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$p, out2$p, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$p, out3$p.value, tolerance = 1e-4, ignore_attr = TRUE)
  expect_snapshot(print(out1))

  out1 <- kruskal_wallis_test(efc, "e17age", by = "c172code", weights = "weight")
})

test_that("kruskal_wallis_test counts only groups and observations entering the test", {
  set.seed(1)
  data <- data.frame(
    y = rnorm(60),
    g = rep(c("a", "b", "c"), 20),
    w = runif(60, 0.5, 2)
  )
  data$y[data$g == "c"] <- NA
  data$y[1] <- NA

  result <- kruskal_wallis_test(data, "y", "g")
  reference <- kruskal.test(y ~ factor(g), data = data)
  expect_equal(unname(attr(result, "n_groups")), c(19, 20))
  expect_equal(result$Chi2, unname(reference$statistic), ignore_attr = TRUE)
  expect_equal(result$df, unname(reference$parameter), ignore_attr = TRUE)

  weighted <- kruskal_wallis_test(data, "y", "g", weights = "w")
  expect_length(attr(weighted, "n_groups"), 2)
})

test_that("weighted kruskal_wallis_test reports chi-squared and df for more than two groups", {
  data(efc)
  set.seed(123)
  efc$weight <- abs(rnorm(nrow(efc), 1, 0.3))
  out <- kruskal_wallis_test(efc, "e17age", by = "c172code", weights = "weight")
  dat <- stats::na.omit(efc[c("e17age", "c172code", "weight")])
  design <- survey::svydesign(ids = ~0, data = dat, weights = ~weight)
  ref <- survey::svyranktest(e17age ~ c172code, design, test = "KruskalWallis")
  expect_equal(out$Chi2, unname(ref$parameter), ignore_attr = TRUE)
  expect_equal(out$df, 2, ignore_attr = TRUE)
  expect_equal(out$p, unname(ref$p.value), ignore_attr = TRUE)
})

test_that("weighted kruskal_wallis_test explains when too few groups remain", {
  data <- data.frame(
    y = c(1, 2, NA, NA, 5, 6),
    g = rep(c("a", "b", "c"), each = 2),
    w = c(1, 1, 1, 1, NA, NA)
  )
  error_message <- "requires at least two groups"

  expect_error(kruskal_wallis_test(data, "y", "g", weights = "w"), error_message)

  data$w <- NA_real_
  expect_error(kruskal_wallis_test(data, "y", "g", weights = "w"), error_message)
})
