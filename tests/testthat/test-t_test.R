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

test_that("weighted t_test equals unweighted t_test for equal weights", {
  set.seed(123)
  # the second factor level appears first in the data
  d <- data.frame(
    y = c(rnorm(15, 1), rnorm(15, 0)),
    g = rep(c("b", "a"), each = 15),
    w = 1
  )
  d$y2 <- d$y + rnorm(30, 0.4)
  d_small <- d[c(1:9, 16:24), ]

  compare <- list(
    list(d, list(select = "y", by = "g")),
    list(d, list(select = "y", mu = 0.2)),
    list(d, list(select = c("y2", "y"), paired = TRUE)),
    list(d_small, list(select = "y", by = "g")),
    list(d_small, list(select = c("y2", "y"), paired = TRUE))
  )
  for (i in compare) {
    unweighted <- do.call(t_test, c(list(i[[1]]), i[[2]]))
    weighted <- do.call(t_test, c(list(i[[1]]), i[[2]], weights = "w"))
    expect_equal(weighted$statistic, unweighted$statistic, tolerance = 1e-8)
    expect_identical(weighted$effect_size_name, unweighted$effect_size_name)
    expect_equal(weighted$effect_size, unweighted$effect_size, tolerance = 1e-8)
    expect_equal(attr(weighted, "means"), attr(unweighted, "means"), tolerance = 1e-8, ignore_attr = TRUE)
  }
})

test_that("weighted t_test effect size matches data repeated by weight", {
  set.seed(123)
  d <- data.frame(
    y = c(rnorm(15, 1), rnorm(15, 0)),
    g = rep(c("b", "a"), each = 15),
    w = sample(1:3, 30, replace = TRUE)
  )
  long <- d[rep(seq_len(nrow(d)), d$w), ]
  expect_equal(
    t_test(d, "y", mu = 0.2, weights = "w")$effect_size,
    t_test(long, "y", mu = 0.2)$effect_size,
    tolerance = 0.05
  )
  expect_equal(
    t_test(d, "y", by = "g", weights = "w")$effect_size,
    t_test(long, "y", by = "g")$effect_size,
    tolerance = 0.05
  )
})
