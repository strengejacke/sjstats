test_that("auto_prior names the responses in a multivariate brms model", {
  skip_if_not_installed("brms")

  data <- data.frame(
    first_y = 1:5,
    second_y = c(3, 4, 3, 9, 6),
    x = (1:5)^2
  )
  first <- brms::bf(first_y ~ x)
  second <- brms::bf(second_y ~ first_y + x)
  model <- first + second + brms::set_rescor(FALSE)
  locations <- c(1, 2, 3)

  priors <- auto_prior(model, data, gaussian = TRUE, locations = locations)
  available <- as.data.frame(brms::get_prior(model, data))
  selected <- available$class == "Intercept" |
    (available$class == "b" & nzchar(available$coef))
  keys <- c("resp", "class", "coef")

  expect_s3_class(priors, "brmsprior")
  expect_setequal(
    do.call(paste, as.data.frame(priors)[keys]),
    do.call(paste, available[selected, keys])
  )
  expect_no_error(brms::make_stancode(model, data, prior = priors))

  first_priors <- auto_prior(first, data, gaussian = TRUE, locations = locations)
  second_priors <- auto_prior(second, data, gaussian = TRUE, locations = locations)
  expect_equal(priors$prior[priors$resp == "firsty"], first_priors$prior)
  expect_equal(priors$prior[priors$resp == "secondy"], second_priors$prior)
  expect_true(all(first_priors$resp == ""))
})
