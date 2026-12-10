skip_if_not_installed("datawizard")
skip_if_not_installed("effectsize")

test_that("t_test", {
  data(efc)
  set.seed(123)
  efc$weight <- abs(rnorm(nrow(efc), 1, 0.3))
  expect_snapshot(t_test(efc, "e17age"))
  expect_snapshot(t_test(efc, "e17age", "e16sex"))
  expect_snapshot(t_test(efc, c("e17age", "c160age")))
  expect_snapshot(t_test(efc, c("e17age", "c160age"), paired = TRUE))

  expect_snapshot(t_test(efc, "e17age", weights = "weight"))
  expect_snapshot(t_test(efc, "e17age", "e16sex", weights = "weight"))
  expect_snapshot(t_test(efc, c("e17age", "c160age"), weights = "weight"))
  expect_snapshot(t_test(efc, c("e17age", "c160age"), weights = "weight", paired = TRUE))

  out1 <- t_test(efc, "e17age")
  out2 <- t.test(efc$e17age ~ 1)
  expect_equal(out1$statistic, out2$statistic, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$p, out2$p.value, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$effect_size, 9.774916, tolerance = 1e-4, ignore_attr = TRUE)

  out1 <- t_test(efc, "e17age", "e16sex")
  out2 <- t.test(efc$e17age ~ efc$e16sex)
  expect_equal(out1$statistic, out2$statistic, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$p, out2$p.value, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$effect_size, -0.5641989, tolerance = 1e-4, ignore_attr = TRUE)

  efc$e17age <- as.factor(efc$e17age)
  expect_error(t_test(efc, "e17age", "c161sex"), regex = "Variable provided in `select` must be numeric")
})

test_that("t_test reports counts for the groups entering the test", {
  data <- subset(iris, Species != "setosa")
  data$Species <- factor(data$Species, levels = c("setosa", "virginica", "versicolor"))
  data$Sepal.Length[c(1, 2)] <- NA
  data$Species[51] <- NA

  result <- t_test(data, "Sepal.Length", "Species")
  reference <- stats::t.test(Sepal.Length ~ Species, data = data)

  expect_identical(attr(result, "group_labels"), c("virginica", "versicolor"))
  expect_identical(attr(result, "n_groups"), c("N Group 1" = 49, "N Group 2" = 48))
  expect_equal(attr(result, "means"), unname(reference$estimate))
  expect_equal(result$statistic, unname(reference$statistic))
  expect_equal(result$df, unname(reference$parameter))
  expect_equal(result$p, reference$p.value)
})

test_that("t_test, paired needs two variables", {
  d <- data.frame(y = c(1, 2, 3, 4, 5, 6, 7, 8, 2, 3), g = rep(c("a", "b"), 5))
  expect_error(t_test(d, "y", by = "g", paired = TRUE), regexp = "exactly two variables")
  expect_error(t_test(d, "y", paired = TRUE), regexp = "exactly two variables")
})
