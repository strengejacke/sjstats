skip_if_not_installed("survey")
skip_if_not_installed("datawizard")
skip_if_not_installed("coin")

test_that("wilcoxon_test", {
  data(mtcars)
  out1 <- wilcoxon_test(mtcars, "mpg")
  out2 <- wilcox.test(mtcars$mpg ~ 1, exact = FALSE)
  expect_equal(out1$v, out2$statistic, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$p, out2$p.value, tolerance = 1e-4, ignore_attr = TRUE)
  expect_snapshot(print(out1))

  out1 <- wilcoxon_test(mtcars, c("mpg", "hp"))
  out2 <- wilcox.test(mtcars$mpg, mtcars$hp, paired = TRUE, exact = FALSE)
  expect_equal(out1$v, out2$statistic, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(out1$p, out2$p.value, tolerance = 1e-4, ignore_attr = TRUE)
  expect_snapshot(print(out1))

  data(iris)
  d <- iris[iris$Species != "setosa", ]
  # integer-valued data without zero differences: the statistic V is the same
  # in R < 4.6.0 (zeros dropped, ties by floating point noise) and in R >= 4.6.0
  # (Pratt zero handling, rounding to 7 digits)
  d$Petal.Width <- round(d$Petal.Width * 10)
  out <- wilcoxon_test(d, "Petal.Width", by = "Species")
  expect_snapshot(print(out))
})
