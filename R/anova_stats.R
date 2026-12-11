#' @title Effect size statistics for anova
#' @name anova_stats
#' @description Returns the (partial) eta-squared, (partial) omega-squared,
#'   epsilon-squared statistic or Cohen's F for all terms in an anovas.
#'   \code{anova_stats()} returns a tidy summary, including all these statistics
#'   and power for each term.
#'
#' @param model A fitted anova-model of class \code{aov} or \code{anova}. Other
#'   models are coerced to \code{\link[stats]{anova}}.
#' @param digits Amount of digits for returned values.
#'
#' @details These ANOVA effect sizes require sums of squares for the model terms
#'   and residuals. The `Deviance` column in an analysis-of-deviance table
#'   reports changes in deviance between nested models.
#'
#' @return A data frame with all statistics is returned (excluding confidence intervals).
#'
#' @references Levine TR, Hullett CR (2002): Eta Squared, Partial Eta Squared, and Misreporting of Effect Size in Communication Research.
#'   \cr \cr
#'   Tippey K, Longnecker MT (2016): An Ad Hoc Method for Computing Pseudo-Effect Size for Mixed Model.
#'
#' @examplesIf requireNamespace("car")
#' # load sample data
#' data(efc)
#'
#' # fit linear model
#' fit <- aov(
#'   c12hour ~ as.factor(e42dep) + as.factor(c172code) + c160age,
#'   data = efc
#' )
#' anova_stats(car::Anova(fit, type = 2))
#' @export
anova_stats <- function(model, digits = 3) {
  # .Deprecated("effectsize::effectsize()", package = "effectsize")

  # get tidy summary table
  aov.sum <- aov_stat_summary(model)

  stratified <- inherits(model, "aovlist")
  rows <- aov_stat_rows(aov.sum, stratified)
  etasq <- aov_stat_core(aov.sum, "eta", rows)
  partial.etasq <- aov_stat_core(aov.sum, "peta", rows)
  omegasq <- aov_stat_core(aov.sum, "omega", rows)
  partial.omegasq <- aov_stat_core(aov.sum, "pomega", rows)
  epsilonsq <- aov_stat_core(aov.sum, "epsilon", rows)
  cohens.f <- sqrt(partial.etasq / (1 - partial.etasq))

  as_power <- tryCatch(
    .calculate_power(
      df1 = aov.sum$df[rows$effects],
      df2 = aov.sum$df[rows$residuals],
      effect_size = cohens.f^2
    ),
    error = function(x) NA_real_
  )
  metrics <- data.frame(etasq, partial.etasq, omegasq, partial.omegasq, epsilonsq, cohens.f)
  effect_row <- match(seq_len(nrow(aov.sum)), rows$effects)
  if (stratified) {
    metrics <- metrics[effect_row, , drop = FALSE]
    rownames(metrics) <- NULL
  } else {
    metrics <- rbind(metrics, as.data.frame(lapply(metrics, function(x) NA_real_)))
  }
  out <- cbind(metrics, data.frame(aov.sum), power = as_power[effect_row])
  out[] <- lapply(out, function(i) {
    if (is.numeric(i)) {
      round(i, digits)
    } else {
      i
    }
  })

  class(out) <- c("sj_anova_stat", class(out))
  out
}


aov_stat <- function(model, type) {
  aov.sum <- aov_stat_summary(model)
  rows <- aov_stat_rows(aov.sum, inherits(model, "aovlist"))
  aov.res <- aov_stat_core(aov.sum, type, rows)

  if (obj_has_name(aov.sum, "stratum"))
    attr(aov.res, "stratum") <- aov.sum[["stratum"]][rows$effects]

  aov.res
}


aov_stat_summary <- function(model) {
  insight::check_if_installed("parameters")
  # check if we have a mixed model
  mm <- is_merMod(model)
  ori.model <- model

  # check that model inherits from correct class
  # else, try to coerce to anova table
  if (!inherits(model, c("Gam", "aov", "anova", "anova.rms", "aovlist")))
    model <- stats::anova(model)

  # get summary table
  aov.sum <- insight::standardize_names(as.data.frame(parameters::model_parameters(model)), style = "broom")

  # for mixed models, add information on residuals
  if (mm) {
    res <- stats::residuals(ori.model)
    aov.sum <- rbind(
      aov.sum,
      data_frame(
        term = "Residuals",
        df = length(res) - sum(aov.sum[["df"]]),
        sumsq = sum(res^2, na.rm = TRUE),
        meansq = mse(ori.model),
        statistic = NA
      )
    )
  }


  # check if object has sums of square
  if (!obj_has_name(aov.sum, "sumsq")) {
    msg <- "Model object has no sums of squares. Cannot compute effect size statistic."
    if (inherits(model, "anova") && obj_has_name(model, "Deviance")) {
      msg <- paste(msg, "The 'Deviance' column reports changes in deviance between models.")
    }
    stop(msg, call. = FALSE)
  }


  # need special handling for rms-anova
  if (inherits(model, "anova.rms"))
    colnames(aov.sum) <- c("term", "df", "sumsq", "meansq", "statistic", "p.value")

  # for car::Anova, the meansq-column might be missing, so add it manually
  if (!obj_has_name(aov.sum, "meansq")) {
    pos_sumsq <- which(colnames(aov.sum) == "sumsq")
    aov.sum <- cbind(
      aov.sum[1:pos_sumsq],
      data.frame(meansq = aov.sum$sumsq / aov.sum$df),
      aov.sum[(pos_sumsq + 1):ncol(aov.sum)]
    )
  }

  intercept <- .which_intercept(aov.sum$term)
  if (length(intercept) > 0) {
    aov.sum <- aov.sum[-intercept, ]
  }

  aov.sum
}



aov_stat_rows <- function(aov.sum, stratified) {
  if (!stratified) {
    effects <- seq_len(max(0L, nrow(aov.sum) - 1L))
    return(list(effects = effects, residuals = rep(nrow(aov.sum), length(effects))))
  }

  strata <- aov.sum[["stratum"]]
  if (is.null(strata)) {
    strata <- aov.sum[["group"]]
  }
  if (is.null(strata)) {
    stop("Cannot identify error strata in the ANOVA table.", call. = FALSE)
  }

  residuals <- which(trimws(aov.sum$term) == "Residuals")
  effects <- setdiff(seq_len(nrow(aov.sum)), residuals)
  list(effects = effects, residuals = residuals[match(strata[effects], strata[residuals])])
}


aov_stat_core <- function(aov.sum, type, rows) {
  meansq.resid <- aov.sum$meansq[rows$residuals]
  ss.resid <- aov.sum$sumsq[rows$residuals]
  ss.total <- sum(aov.sum$sumsq)
  ss.term <- aov.sum$sumsq[rows$effects]
  df.term <- aov.sum$df[rows$effects]
  meansq.term <- aov.sum$meansq[rows$effects]
  N <- sum(aov.sum$df) + 1

  aovstat <- switch(type,
    omega = (ss.term - df.term * meansq.resid) / (ss.total + meansq.resid),
    pomega = (df.term * (meansq.term - meansq.resid)) / (df.term * meansq.term + (N - df.term) * meansq.resid),
    epsilon = (ss.term - df.term * meansq.resid) / ss.total,
    eta = ss.term / ss.total,
    cohens.f = ,
    peta = ss.term / (ss.term + ss.resid)
  )

  if (type == "cohens.f") aovstat <- sqrt(aovstat / (1 - aovstat))
  names(aovstat) <- aov.sum$term[rows$effects]
  aovstat
}


.which_intercept <- function(x) {
  which(tolower(x) %in% c("(intercept)_zi", "intercept (zero-inflated)", "intercept", "zi_intercept", "(intercept)", "b_intercept", "b_zi_intercept"))
}


.calculate_power <- function(df1, df2, effect_size) {
  if (any(effect_size < 0)) {
    return(NA)
  }
  if (!is.null(df1) && any(df1 < 1)) {
    return(NA)
  }
  if (!is.null(df2) && any(df2 < 1)) {
    return(NA)
  }
  lambda <- effect_size * (df1 + df2 + 1)
  stats::pf(
    stats::qf(0.05, df1 = df1, df2 = df2, lower.tail = FALSE),
    df1 = df1,
    df2 = df2,
    ncp = lambda,
    lower.tail = FALSE
  )
}
