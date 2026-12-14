test_that("crosstable_statistics() returns a terminated phi entity", {
  tab <- table(c(1, 1, 1, 2, 2, 2, 1, 2, 1, 2), c(1, 1, 2, 2, 2, 1, 1, 2, 1, 2))
  out <- crosstable_statistics(tab, statistics = "phi")
  expect_identical(out$method.html, "&phi;")
})
