#' @title Deprecated functions
#' @name r2
#' @aliases odds_to_rr
#' @description A list of deprecated functions.
#'
#' @param x An object.
#' @param ... Currently not used.
#'
#' @details Use [effectsize::oddsratio_to_riskratio()] for the conversion
#' formerly provided by `odds_to_rr()`. Pass a fitted logistic regression
#' model to convert its odds ratios to risk ratios. The function uses the
#' fitted risk at the model intercept as `p0` by default. Supply `p0` to
#' choose a reference risk.
#'
#' For an interaction model, compare fitted risks at specific predictor
#' values. Pass the fitted model to [stats::predict()] with
#' `type = "response"` for a reference profile and a comparison profile.
#' Divide the comparison risk by the reference risk to get the risk ratio.
#'
#' @return Nothing.
#'
#' @examples
#' model <- glm(am ~ vs, data = mtcars, family = binomial())
#' p0 <- predict(model, newdata = data.frame(vs = 0), type = "response")
#' effectsize::oddsratio_to_riskratio(model, p0 = p0)
#'
#' # Compare 20 mpg with 15 mpg at a fixed weight.
#' model_with_interaction <- stats::glm(vs ~ mpg * wt,
#'   data = mtcars, family = stats::binomial()
#' )
#' profiles <- data.frame(mpg = c(15, 20), wt = 2.5)
#' risk <- stats::predict(model_with_interaction,
#'   newdata = profiles, type = "response"
#' )
#' unname(risk[2L] / risk[1L])
#'
#' @export
r2 <- function(x) {
  .Defunct("performance::r2()")
  performance::r2(x)
}


#' @rdname r2
#' @export
cohens_f <- function(x, ...) {
  .Defunct("effectsize::cohens_f()")
  effectsize::cohens_f(x)
}


#' @rdname r2
#' @export
eta_sq <- function(x, ...) {
  .Defunct("effectsize::eta_squared()")
  effectsize::eta_squared(x)
}


#' @rdname r2
#' @export
epsilon_sq <- function(x, ...) {
  .Defunct("effectsize::epsilon_squared()")
  effectsize::epsilon_squared(x)
}


#' @rdname r2
#' @export
omega_sq <- function(x, ...) {
  .Defunct("effectsize::omega_sqared()")
  effectsize::omega_squared(x)
}


#' @rdname r2
#' @export
scale_weights <- function(x, ...) {
  .Defunct("datawizard::rescale_weights()")
  datawizard::rescale_weights(x, ...)
}


#' @rdname r2
#' @export
robust <- function(x, ...) {
  .Defunct("parameters::standard_error()")
  parameters::standard_error(x, ...)
}


#' @rdname r2
#' @export
icc <- function(x) {
  .Defunct("performance::icc()")
  performance::icc(x)
}

#' @rdname r2
#' @export
p_value <- function(x, ...) {
  .Defunct("parameters::p_value()")
  parameters::p_value(x)
}


#' @rdname r2
#' @export
se <- function(x, ...) {
  .Defunct("parameters::standard_error()")
  parameters::standard_error(x)
}


#' @rdname r2
#' @export
means_by_group <- function(x, ...) {
  .Defunct("datawizard::means_by_group()")
  datawizard::means_by_group(x, ...)
}


#' @rdname r2
#' @export
mean_n <- function(x, ...) {
  .Defunct("datawizard::row_means()")
  datawizard::row_means(x, ...)
}
