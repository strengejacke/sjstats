test_that("repeated measures use residuals from each error stratum", {
  dat <- expand.grid(
    when = factor(c("pre", "mid", "post")),
    participant = factor(1:10)
  )
  dat$arm <- factor(as.integer(dat$participant) > 5)
  dat$value <- sin(seq_len(nrow(dat))) +
    as.integer(dat$when) * as.integer(dat$arm)
  model <- aov(value ~ when * arm + Error(participant / when), data = dat)

  expected <- do.call(c, unname(lapply(summary(model), function(stratum) {
    aov_table <- stratum[[1]]
    terms <- trimws(rownames(aov_table))
    residual <- terms == "Residuals"
    effect_ss <- aov_table[!residual, "Sum Sq"]
    setNames(effect_ss / (effect_ss + aov_table[residual, "Sum Sq"]), terms[!residual])
  })))
  result <- anova_stats(model, digits = 10)
  effects <- result$term %in% names(expected)

  expect_setequal(result$term[effects], names(expected))
  expect_equal(result$partial.etasq[effects], unname(expected[result$term[effects]]))
  expect_equal(result$cohens.f[effects], sqrt(result$partial.etasq[effects] / (1 - result$partial.etasq[effects])))
  expect_true(all(is.na(result$partial.etasq[result$term == "Residuals"])))
  expect_true(all(is.na(result$power[result$term == "Residuals"])))
})

test_that("a regular ANOVA uses its common residual row", {
  model <- aov(mpg ~ factor(cyl), data = mtcars)
  aov_table <- summary(model)[[1]]
  expected <- aov_table[1, "Sum Sq"] / sum(aov_table[, "Sum Sq"])
  result <- anova_stats(model, digits = 10)

  expect_identical(rownames(result), c("factor(cyl)", "1"))
  expect_equal(result$partial.etasq, c(expected, NA_real_))
  expect_equal(result$cohens.f, c(sqrt(expected / (1 - expected)), NA_real_))
})

test_that("analysis-of-deviance tables are identified in the error", {
  model <- glm(vs ~ wt + mpg, data = mtcars, family = binomial())
  table <- anova(model, test = "Chisq")
  hint <- "The 'Deviance' column reports changes in deviance between models."

  expect_error(anova_stats(model), hint, fixed = TRUE)
  expect_error(anova_stats(table), hint, fixed = TRUE)
})
