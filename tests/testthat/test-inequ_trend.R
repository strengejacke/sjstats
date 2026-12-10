test_that("plot.sj_inequ_trend draws the prevalences in the first plot", {
  skip_if_not_installed("ggplot2")
  lo <- 200 * 0.99^(0:39)
  hi <- 100 * 0.97^(0:39)
  x <- inequ_trend(data.frame(lo, hi), "lo", "hi")
  out <- NULL
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(out <- plot(x))
  expect_named(out, c("prevalences", "inequalities"))
  expect_setequal(unique(out$prevalences$data$grp), c("lo", "hi"))
  expect_equal(out$prevalences$data$y[out$prevalences$data$grp == "lo"], lo)
  expect_setequal(unique(out$inequalities$data$grp), c("Rate Ratios", "Rate Differences"))
})
