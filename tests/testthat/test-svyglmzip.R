test_that("svyglm.zip returns Pearson and response residuals for fitted rows", {
  skip_if_not_installed("survey")
  skip_if_not_installed("pscl")

  set.seed(723)
  n <- 500
  x <- rep(c(-0.6, 0.4), each = n / 2)
  offset <- rep(c(-0.3, 0.1, 0.3, -0.1), length.out = n)
  z <- stats::rnorm(n) / 4
  count <- stats::rpois(n, exp(0.7 + 0.25 * x + offset))
  count[stats::runif(n) < stats::plogis(-0.5 + 0.6 * z)] <- 0
  data <- data.frame(count, x, z, exposure = exp(offset), weight = stats::runif(n, 0.7, 2.3))
  data$z[c(11, 25)] <- NA_real_

  design <- survey::svydesign(ids = ~1, weights = ~weight, data = data)
  fit <- svyglm.zip(count ~ x + offset(log(exposure)) | z, design)

  used <- stats::na.omit(data)
  coefficients <- stats::coef(fit)
  lambda <- exp(coefficients[["eta.(Intercept)"]] + coefficients[["eta.x"]] * used$x) * used$exposure
  zero <- stats::plogis(coefficients[["logitp.(Intercept)"]] + coefficients[["logitp.z"]] * used$z)
  values <- 0:50
  probabilities <- outer(lambda, values, function(rate, y) stats::dpois(y, rate)) * (1 - zero)
  probabilities[, 1] <- probabilities[, 1] + zero
  mean <- drop(probabilities %*% values)
  variance <- drop(probabilities %*% values^2) - mean^2
  response <- stats::setNames(used$count - mean, rownames(used))

  expect_equal(stats::residuals(fit, type = "response"), response)
  expect_equal(stats::resid(fit, type = "pearson"), response / sqrt(variance))
})
