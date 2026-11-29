#' Forest plot for meta-analysis of survival rates
#'
#' \code{forest_surv} is a function to draw a forest plot using a
#' \code{metagen} object of a survival rate meta-analysis based on the
#' \code{metagen} function.
#' The data frame output from the \code{impute_se_surv} function
#' should be used as input to the \code{metagen} function.
#'
#' @param metares a \code{metagen} object for the meta-analysis of survival
#'   rate.
#' @param method a character value specifying the estimation method for
#'   confidence intervals used in the \code{impute_se_surv} function.
#'   Choose from "plain", "log", and "log-log". Default is "log-log".
#' @param percent a logical value that specifies the scale of the display;
#'   \code{TRUE} for a percentage scale (0 to 100),
#'   \code{FALSE} for a rate scale (0 to 1).
#'   Default is \code{TRUE}.
#' @param xlim a numeric vector of length 2 that specifies the horizontal limits
#'   of the plot region. If unspecified, the function sets the horizontal plot
#'   limits to some sensible values.
#' @param estlab a character value for the label of the estimation target.
#'   Default is "Survival (\%)".
#' @param digits a numeric value specifying the number of decimal places to
#'   be displayed. Default is \code{1}.
#' @param n a character value for the Variable name for the sample size of
#'   each study. Default is “n”.
#'
#' @param ... Additional arguments to be passed to the \code{forest} function.
#'
#' @details In meta-analyses of survival rates, precision information (i.e.,
#' confidence intervals) may be missing in some studies.
#' Excluding studies with missing precision information may significantly reduce
#' the accuracy and reliability of survival rate estimators in meta-analyses.
#' This function imputes precision information using data commonly
#' available from study literature, such as sample size, number of events,
#' and risk set size at a time point of interest.
#' It then returns a data frame with the variables necessary for meta-analysis
#' added. Even when no data are missing, it can still be used as a
#' preprocessing step in meta-analysis of survival rates.
#'
#' With \pkg{meta} version 9.0-0 or later, the default call uses
#' \code{layout = "meta8"} to display survival estimates, confidence
#' intervals, and weights on the right. Supply \code{layout} through
#' \code{...} to select a different layout.
#'
#' @return a forest plot created with the \code{forest} function in the
#'   \code{meta} package.
#'
#'
#' @seealso \code{\link[meta]{metagen}}
#'
#' @examples
#' library(metaSurvMissCI)
#' library(meta)
#' data("metadata_chordoma")
#' impdata <- impute_se_surv(data = metadata_chordoma, St = "PFS5y",
#'                        LCL = "PFSL5y", UCL = "PFSU5y", n = "n",
#'                        nt = "n_5yPFS", ne = "ne_PFS", p = "pr_PFS")
#' meta_imp <- metagen(TE = tr_St, seTE = tr_SE, studlab = Study,
#'                     data = impdata, method.tau = "REML")
#' forest_surv(meta_imp, xlim = c(30, 100), estlab = "5-year PFS (%)")
#'
#' @importFrom meta forest
#'
#' @export

forest_surv <- function(metares, method = "log-log", percent = TRUE,
                        xlim = NULL, estlab = "Survival (%)", digits = 1,
                        n = "n",
                          ...){
  metar_f <- metares
  cc <- 1
  if (percent) {
    cc <- 100
  }
  if (method == "log-log"){
    metar_f$TE <- exp(-exp(metares$TE)) * cc
    metar_f$lower <- exp(-exp(metares$upper)) * cc
    metar_f$upper <- exp(-exp(metares$lower)) * cc
    metar_f$TE.random <- exp(-exp(metares$TE.random)) * cc
    metar_f$lower.random <- exp(-exp(metares$upper.random)) * cc
    metar_f$upper.random <- exp(-exp(metares$lower.random)) * cc
    metar_f$TE.common <- exp(-exp(metares$TE.common)) * cc
    metar_f$lower.common <- exp(-exp(metares$upper.common)) * cc
    metar_f$upper.common <- exp(-exp(metares$lower.common)) * cc
    if (!is.null(metar_f$TE.random.w)) {
      metar_f$TE.random.w <- exp(-exp(metares$TE.random.w)) * cc
      metar_f$lower.random.w <- exp(-exp(metares$upper.random.w)) * cc
      metar_f$upper.random.w <- exp(-exp(metares$lower.random.w)) * cc
      metar_f$TE.common.w <- exp(-exp(metares$TE.common.w)) * cc
      metar_f$lower.common.w <- exp(-exp(metares$upper.common.w)) * cc
      metar_f$upper.common.w <- exp(-exp(metares$lower.common.w)) * cc
    }
  }
  if (method == "log"){
    metar_f$TE <- exp(metares$TE) * cc
    metar_f$lower <- exp(metares$lower) * cc
    metar_f$upper <- exp(metares$upper) * cc
    metar_f$TE.random <- exp(metares$TE.random) * cc
    metar_f$lower.random <- exp(metares$lower.random) * cc
    metar_f$upper.random <- exp(metares$upper.random) * cc
    metar_f$TE.common <- exp(metares$TE.common) * cc
    metar_f$lower.common <- exp(metares$lower.common) * cc
    metar_f$upper.common <- exp(metares$upper.common) * cc
    if (!is.null(metar_f$TE.random.w)) {
      metar_f$TE.random.w <- exp(metares$TE.random.w) * cc
      metar_f$lower.random.w <- exp(metares$lower.random.w) * cc
      metar_f$upper.random.w <- exp(metares$upper.random.w) * cc
      metar_f$TE.common.w <- exp(metares$TE.common.w) * cc
      metar_f$lower.common.w <- exp(metares$lower.common.w) * cc
      metar_f$upper.common.w <- exp(metares$upper.common.w) * cc
    }
  }
  if (method == "plain"){
    metar_f$TE <- metares$TE * cc
    metar_f$lower <- metares$lower * cc
    metar_f$upper <- metares$upper * cc
    metar_f$TE.random <- metares$TE.random * cc
    metar_f$lower.random <- metares$lower.random * cc
    metar_f$upper.random <- metares$upper.random * cc
    metar_f$TE.common <- metares$TE.common * cc
    metar_f$lower.common <- metares$lower.common * cc
    metar_f$upper.common <- metares$upper.common * cc
    if (!is.null(metar_f$TE.random.w)) {
      metar_f$TE.random.w <- metares$TE.random.w * cc
      metar_f$lower.random.w <- metares$lower.random.w * cc
      metar_f$upper.random.w <- metares$upper.random.w * cc
      metar_f$TE.common.w <- metares$TE.common.w * cc
      metar_f$lower.common.w <- metares$lower.common.w * cc
      metar_f$upper.common.w <- metares$upper.common.w * cc
    }
  }
  if (metares$k == 1) {
    rlab <- c(estlab, "[95%CI]")
  } else {
    rlab <- c(estlab, "[95%CI]", "W(common)", "W(random)")
  }
  plot_call <- quote(forest(
    metar_f, xlim = xlim, leftcols = c("studlab", n),
    leftlabs = c("Study                   ", "N"),
    rightlabs = rlab, digits = digits, ...
  ))
  if (utils::packageVersion("meta") >= "9.0-0") {
    meta_settings <- meta::settings.meta(quietly = TRUE)
    forest_method <- utils::getS3method("forest", "meta",
                                       envir = asNamespace("meta"))
    plot_args <- match.call(forest_method, plot_call, envir = environment())
    if (identical(meta_settings$layout, "meta") &&
        is.null(meta_settings$rightcols) &&
        !any(c("layout", "rightcols") %in% names(plot_args))) {
      plot_call$layout <- "meta8"
      model_args <- c("common", "random", "overall", "study.results",
                      "fixed", "comb.fixed", "comb.random")
      if (any(model_args %in% names(plot_args))) {
        # Let meta label columns when the caller changes the displayed models.
        plot_call$rightlabs <- NULL
      } else if (metares$k > 1) {
        show_weights <- isTRUE(metares$overall) &&
          isTRUE(meta_settings$study.results) &&
          !inherits(metares, "metamerge") && !any(metares$method %in% "GLMM")
        show_common <- isTRUE(metares$common) && any(!is.na(metares$w.common))
        show_random <- isTRUE(metares$random) && any(!is.na(metares$w.random))
        rlab <- rlab[c(TRUE, TRUE, show_weights & c(show_common, show_random))]
      }
    }
  }
  eval(plot_call)

}
