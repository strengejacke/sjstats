test_that("weighted rank tests preserve row weights for wide data", {
  skip_if_not_installed("survey")

  wide <- data.frame(
    .weights = c(1, 2, 3, NA),
    b = 5:8,
    c = c(3, 6, 12, 15),
    group = c(1, 2, 5, 6)
  )
  outcomes <- c(".weights", "b", "c")
  long <- data.frame(
    value = as.vector(t(as.matrix(wide[outcomes]))),
    group = rep(outcomes, times = nrow(wide)),
    weight = rep(wide$group, each = length(outcomes))
  )

  expected_kw <- kruskal_wallis_test(long, "value", "group", weights = "weight")
  expected_kw$data <- ".weights by b"
  expect_equal(kruskal_wallis_test(wide, outcomes, weights = "group"), expected_kw)

  expected_mwu <- mann_whitney_test(
    long[long$group != "c", ], "value", "group", weights = "weight"
  )
  expect_equal(mann_whitney_test(wide, outcomes[1:2], weights = "group"), expected_mwu)
})
