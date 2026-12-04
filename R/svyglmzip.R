utils::globalVariables("scaled.weights")

#' @title Survey-weighted zero-inflated Poisson model
#' @name svyglm.zip
#' @description \code{svyglm.zip()} is an extension to the \CRANpkg{survey}-package
#'                to fit survey-weighted zero-inflated Poisson models. It uses
#'                \code{\link[survey]{svymle}} to fit sampling-weighted
#'                maximum likelihood estimates, based on starting values provided
#'                by \code{\link[pscl]{zeroinfl}}.
#'
#'
#' @param formula An object of class \code{formula}, i.e. a symbolic description
#'          of the model to be fitted. See 'Details' in \code{\link[pscl]{zeroinfl}}.
#' @param design An object of class \code{\link[survey]{svydesign}}, providing
#'          a specification of the survey design.
#' @param ... Other arguments passed down to \code{\link[pscl]{zeroinfl}}.
#'
#' @return An object of class \code{\link[survey]{svymle}} and \code{svyglm.zip},
#'           with some additional information about the model.
#'
#' @details Code modified from https://notstatschat.rbind.io/2015/05/26/zero-inflated-poisson-from-complex-samples/.
#'
#' `residuals()` returns one value per observation used to fit the model.
#' Response residuals are the observed counts minus their fitted mixture means.
#' Pearson residuals divide those differences by the fitted mixture standard
#' deviations.
#'
#' @examples
#' if (require("survey")) {
#'   data(nhanes_sample)
#'   set.seed(123)
#'   nhanes_sample$malepartners <- rpois(nrow(nhanes_sample), 2)
#'   nhanes_sample$malepartners[sample(1:2992, 400)] <- 0
#'
#'   # create survey design
#'   des <- svydesign(
#'     id = ~SDMVPSU,
#'     strat = ~SDMVSTRA,
#'     weights = ~WTINT2YR,
#'     nest = TRUE,
#'     data = nhanes_sample
#'   )
#'
#'   # fit negative binomial regression
#'   fit <- svyglm.zip(
#'     malepartners ~ age + factor(RIDRETH1) | age + factor(RIDRETH1),
#'     des
#'   )
#'
#'   # print coefficients and standard errors
#'   fit
#'
#'   head(residuals(fit, type = "pearson"))
#' }
#' @export
svyglm.zip <- function(formula, design, ...) {
  insight::check_if_installed(c("survey", "pscl"))

  # get design weights. we need to scale these weights for the glm.nb() function
  dw <- stats::weights(design)

  # update design with scaled weights
  design <- stats::update(design, scaled.weights = dw / mean(dw, na.rm = TRUE))

  # fit ZIP model, with scaled design weights
  mod <- suppressWarnings(pscl::zeroinfl(formula, data = stats::model.frame(design), weights = scaled.weights, ...))
  ff <- insight::find_formula(mod)

  # fit survey model, using maximum likelihood estimation
  svyfit <-
    survey::svymle(
      loglike = sjstats_loglik_zip,
      grad = sjstats_score_zip,
      design = design,
      formulas = list(eta = ff$conditional, logitp = ff$zero_inflated),
      start = stats::coef(mod),
      na.action = "na.omit"
    )

  # add additoinal information
  class(svyfit) <- c("svyglm.zip", class(svyfit))
  attr(svyfit, "zip.terms") <- all.vars(formula)
  attr(svyfit, "zip.formula") <- formula

  svyfit$deviance <- mod$deviance
  svyfit$df.residuals <- mod$df.residuals
  svyfit$df <- length(stats::coef(mod)) + 1
  svyfit$aic <- mod$aic

  svyfit
}

#' @rdname svyglm.zip
#' @param object A fitted `svyglm.zip` model.
#' @param type Type of residuals to return, either `"pearson"` or `"response"`.
#' @export
residuals.svyglm.zip <- function(object, type = c("pearson", "response"), ...) {
  type <- match.arg(type)
  insight::check_if_installed("survey")
  data <- stats::model.frame(object$design)
  count_formula <- stats::formula(object)
  rhs <- count_formula[[3L]]
  if (is.call(rhs) && identical(rhs[[1L]], quote(`|`))) {
    count_formula[[3L]] <- rhs[[2L]]
    zero_formula <- stats::as.formula(call("~", rhs[[3L]]), env = environment(count_formula))
  } else {
    zero_formula <- stats::delete.response(stats::terms(count_formula, data = data))
  }

  count_frame <- stats::model.frame(count_formula, data = data)
  zero_frame <- stats::model.frame(zero_formula, data = data)
  coefficients <- stats::coef(object)
  rate <- exp(.svyglm_zip_predictor(count_frame, coefficients, "eta."))
  zero_logit <- .svyglm_zip_predictor(zero_frame, coefficients, "logitp.")
  fitted_mean <- stats::plogis(-zero_logit) * rate
  residuals <- stats::setNames(stats::model.response(count_frame) - fitted_mean, rownames(count_frame))

  if (type == "pearson") {
    residuals <- residuals / sqrt(fitted_mean * (1 + stats::plogis(zero_logit) * rate))
  }
  residuals
}

.svyglm_zip_predictor <- function(frame, coefficients, prefix) {
  matrix <- stats::model.matrix(stats::terms(frame), frame)
  link <- drop(matrix %*% coefficients[paste0(prefix, colnames(matrix))])
  offset <- stats::model.offset(frame)
  if (!is.null(offset)) {
    link <- link + offset
  }
  link
}

# log-likelihood function used in "svymle()"
sjstats_loglik_zip <- function(y, eta, logitp) {
  mu <- exp(eta)
  p <- exp(logitp) / (1 + exp(logitp))
  log(p * (y == 0) + (1 - p) * stats::dpois(y, mu))
}


sjstats_dlogitp = function(y, eta, logitp) {
  mu <- exp(eta)
  p <- exp(logitp) / (1 + exp(logitp))
  dexpit <- p / (1 + p) ^ 2
  num <- dexpit * (y == 0) - dexpit * stats::dpois(y, mu)
  denom <- p * (y == 0) + (1 - p) * stats::dpois(y, mu)
  num / denom
}

# derivative
sjstats_deta_zip <- function(y, eta, logitp) {
  mu <- exp(eta)
  p <-  exp(logitp) / (1 + exp(logitp))
  dmutoy <- 0 * y
  dmutoy[y > 0] = exp(-mu[y > 0]) * mu[y > 0] ^ (y[y > 0] - 1) / factorial(y[y > 0] - 1)
  num = (1 - p) * (-stats::dpois(y, mu) + dmutoy)
  denom = p * (y == 0) + (1 - p) * stats::dpois(y, mu)
  num / denom
}

# score function, combines derivatives
sjstats_score_zip <- function(y, eta, logitp) {
  cbind(sjstats_deta_zip(y, eta, logitp), sjstats_dlogitp(y, eta, logitp))
}
