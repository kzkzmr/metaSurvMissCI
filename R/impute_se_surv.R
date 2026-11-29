#' Impute missing precision information for meta-analysis of survival rates
#'
#' \code{impute_se_surv} imputes missing standard errors (SEs) for
#' meta-analysis of survival rates and returns the survival estimates and
#' SEs on a common analysis scale. It extends the method of Maruo et al.
#' (2025) with the two refinements of Maruo et al. (2026).
#'
#' @param data A data frame with one row per study at the same evaluation time.
#'   The columns named by \code{St}, \code{LCL}, \code{UCL}, and \code{n}
#'   must be present. Use \code{NA} for unavailable values.
#' @param St Name of the column containing Kaplan--Meier survival estimates
#'   at the evaluation time.
#' @param LCL Name of the column containing the lower limits of the reported
#'   95\% confidence intervals (CIs).
#' @param UCL Name of the column containing the upper limits of the reported
#'   95\% CIs.
#' @param n Name of the column containing initial sample sizes.
#' @param nt Name of the column containing risk-set sizes at the evaluation
#'   time. The default is \code{NULL}.
#' @param ne Name of the column containing total event counts over follow-up.
#'   The default is \code{NULL}.
#' @param p Name of the column containing overall event proportions over
#'   follow-up. The default is \code{NULL}. For studies without a reported
#'   proportion, the function uses \code{ne / n} when available.
#' @param method Scale of the returned survival estimates and SEs. Choose
#'   \code{"plain"}, \code{"log"}, or \code{"log-log"} (default).
#' @param methodvar Name of a column giving the scale used to calculate the
#'   reported CI for each study. Valid values are \code{"plain"}, \code{"log"},
#'   and \code{"log-log"}. When a CI scale is unavailable, including when
#'   \code{methodvar = NULL} (default), it is identified from the symmetry of
#'   the CI on the candidate scales.
#' @param symmety_lim Maximum accepted CI asymmetry when inferring its scale,
#'   measured as the absolute difference between 1 and the ratio of the two
#'   distances from the estimate to the confidence limits. The default is 0.1.
#' @param percent_scale Logical. If \code{TRUE}, \code{St}, \code{LCL},
#'   \code{UCL}, and \code{p} are supplied as percentages (0--100).
#'   The default is \code{FALSE}, for proportions (0--1).
#' @param nt_method Method for estimating a missing risk-set size when an SE
#'   cannot be obtained from the CI. \code{"borrow"} (default) uses a weighted
#'   mean of time-specific event proportions from other studies.
#'   \code{"pr"} uses the study's overall event proportion.
#' @param boundary_method Method for handling a survival estimate of 1.
#'   \code{"pseudo_event"} (default) uses a fractional pseudo-event.
#'   \code{"fixed"} replaces the estimate with \code{fixed_surv}.
#' @param fixed_surv Survival probability in (0, 1) used with
#'   \code{boundary_method = "fixed"}. The default is 0.99.
#' @param cc Positive number of pseudo-events for
#'   \code{boundary_method = "pseudo_event"}. The default is 0.5.
#' @param borrow_fallback Action when \code{nt_method = "borrow"} and no
#'   usable donors are available. \code{"none"} (default) leaves the SE
#'   missing. \code{"pr"} uses the study's overall event proportion if
#'   available.
#' @param warn Logical. The default, \code{TRUE}, enables warnings about
#'   missing survival probabilities, observed empty risk sets, and boundary
#'   estimates.
#'
#' @details In meta-analyses of survival rates, precision information may be
#' missing in some studies. Excluding these studies can reduce the precision
#' of pooled survival estimates. The function derives SEs from usable CIs
#' and imputes missing SEs using reported aggregate information. It can
#' also be used as a preprocessing step when all CIs are available.
#'
#' With the default boundary correction and an observed risk-set size, an
#' estimate of 1 is reduced by \code{2 * cc / (n + nt)} and the risk-set
#' size is reduced by \code{cc}. With a missing risk-set size, the estimated
#' event proportion is used to obtain both values. The correction
#' \code{"boundary"} is an alias for \code{"pseudo_event"}. An estimate of
#' 0 is replaced by 0.01 and excluded from borrowing. CIs are treated as
#' unavailable at either boundary.
#'
#' With the default borrowing method, studies reporting a survival estimate
#' and risk-set size at the same time can contribute even when their CIs
#' are missing. The time-specific event proportion is the proportion of
#' events among individuals who have left the risk set by that time. The
#' donor weights are the initial sample sizes minus the effective risk-set
#' sizes. The weighted mean is used to estimate the missing risk-set size,
#' and the target study's survival estimate and effective risk-set size are
#' then used to impute its SE. When all risk-set sizes are missing, use
#' \code{borrow_fallback = "pr"} to allow the available overall event
#' proportions to be used.
#'
#' The Greenwood approximation uses the risk-set factor
#' \eqn{1/n_{rt} - 1/n_r}{1/nt - 1/n}. Use
#' \code{\link{impute_se_surv_legacy}} to reproduce analyses using the
#' original implementation, including its original summation limits.
#'
#' @return The input data frame with the following additional variables.
#' Rows with missing survival estimates or observed empty risk sets have
#' missing analysis quantities.
#' \describe{
#'   \item{\code{tr_St}}{Survival rate on the scale selected by \code{method}.}
#'   \item{\code{tr_SE}}{SE on the same scale.}
#'   \item{\code{prt}}{Time-specific event proportion estimated for the study.}
#'   \item{\code{imputed}}{\code{1} if SE imputation was attempted,
#'     including when the SE remains missing, \code{0} if the SE was derived
#'     from a CI, and \code{NA} for excluded rows.}
#'   \item{\code{St_used}, \code{nt_used}}{Survival probability and risk-set
#'     size after any correction or estimation.}
#'   \item{\code{prt_source}, \code{nt_source}}{Sources of the information used
#'     to estimate the time-specific event proportion and risk-set size.}
#'   \item{\code{prt_borrow}, \code{borrow_weight_sum}}{Weighted donor mean
#'     and sum of donor weights.}
#'   \item{\code{n_borrow_source}, \code{n_borrow_source_nt},
#'     \code{n_borrow_source_ci}}{Number of donors overall, from survival and
#'     risk-set size, and from CIs, respectively. For included rows,
#'     \code{n_borrow_source_ci} is 0 because every donor value is estimated
#'     from survival and risk-set size.}
#'   \item{\code{borrow_fallback}, \code{boundary_corrected}}{Indicators that
#'     fallback to the overall event proportion was selected and that the
#'     input survival probability was 0 or 1, respectively.}
#' }
#'
#' @references
#' Maruo K, Yamaguchi Y, Ishii R, Noma H, Gosho M (2025).
#' Simple imputation method for meta-analysis of survival rates when precision
#' information is missing. \emph{Research Synthesis Methods}, 16(6), 937--952.
#' \doi{10.1017/rsm.2025.10024}
#'
#' Maruo K, Yamaguchi Y, Ishii R, Noma H, Gosho M (2026).
#' Refinements to precision-information imputation in meta-analysis of
#' survival rates: Boundary correction and cross-study borrowing.
#' arXiv:2611.33600. \url{https://arxiv.org/abs/2611.33600}
#'
#' @seealso
#' \code{\link{impute_se_surv_legacy}} for the original implementation,
#' \code{\link[meta]{metagen}} from the \pkg{meta} package for pooling
#' \code{tr_St} and \code{tr_SE}, and \code{\link{forest_surv}} for a forest plot.
#'
#' @examples
#' data("metadata_chordoma")
#' mets <- impute_se_surv(data = metadata_chordoma, St = "PFS5y",
#'                       LCL = "PFSL5y", UCL = "PFSU5y", n = "n",
#'                       nt = "n_5yPFS", ne = "ne_PFS", p = "pr_PFS")
#'
#' # A study with a missing risk-set size borrows from other studies.
#' studies <- data.frame(
#'   survival = c(0.80, 0.75, 1),
#'   lower = NA_real_, upper = NA_real_,
#'   sample_size = c(40, 40, 20),
#'   at_risk = c(25, NA, 20)
#' )
#' estimates <- impute_se_surv(
#'   studies, St = "survival", LCL = "lower", UCL = "upper",
#'   n = "sample_size", nt = "at_risk"
#' )
#' estimates[, c("tr_St", "tr_SE", "imputed", "nt_source")]
#'
#' @export

impute_se_surv <- function(
  data,
  St,
  LCL,
  UCL,
  n,
  nt = NULL,
  ne = NULL,
  p = NULL,
  method = "log-log",
  methodvar = NULL,
  symmety_lim = 0.1,
  percent_scale = FALSE,
  nt_method = "borrow",
  boundary_method = "pseudo_event",
  fixed_surv = 0.99,
  cc = 0.5,
  borrow_fallback = "none",
  warn = TRUE
) {
  nt_method <- match.arg(nt_method, c("pr", "borrow"))
  boundary_method <- match.arg(
    boundary_method,
    c("fixed", "pseudo_event", "boundary")
  )
  if (boundary_method == "boundary") {
    boundary_method <- "pseudo_event"
  }
  borrow_fallback <- match.arg(borrow_fallback, c("none", "pr"))

  if (!is.data.frame(data)) {
    stop("data must be a data frame.")
  }
  data <- as.data.frame(data)
  columns <- c(St, LCL, UCL, n, nt, ne, p, methodvar)
  unknown <- setdiff(columns, names(data))
  if (length(unknown) > 0L) {
    stop("Columns not found in data: ", paste(unknown, collapse = ", "))
  }

  ci_methods <- c("log-log", "log", "plain")
  if (!(method %in% ci_methods)) {
    stop('method must be selected from c("log-log", "log", "plain").')
  }
  if (!is.numeric(cc) || length(cc) != 1L || !is.finite(cc) || cc <= 0) {
    stop("cc must be a single positive numeric value.")
  }
  if (
    !is.numeric(fixed_surv) || length(fixed_surv) != 1L ||
      !is.finite(fixed_surv) || fixed_surv <= 0 || fixed_surv >= 1
  ) {
    stop("fixed_surv must be strictly between 0 and 1.")
  }

  missing_surv <- is.na(data[[St]])
  empty_risk_set <- rep(FALSE, nrow(data))
  if (!is.null(nt)) {
    empty_risk_set <- data[[nt]] %in% 0
  }
  included_rows <- which(!missing_surv & !empty_risk_set)
  n_studies <- length(included_rows)

  # Set up analysis columns even when all studies are excluded.
  out <- data
  missing_numeric <- rep(NA_real_, nrow(data))
  missing_integer <- rep(NA_integer_, nrow(data))
  missing_character <- rep(NA_character_, nrow(data))
  out$St_used <- missing_numeric
  out$tr_St <- missing_numeric
  out$tr_SE <- missing_numeric
  out$prt <- missing_numeric
  out$imputed <- missing_integer
  out$nt_used <- missing_numeric
  out$prt_source <- missing_character
  out$nt_source <- missing_character
  out$prt_borrow <- missing_numeric
  out$n_borrow_source <- missing_integer
  out$n_borrow_source_ci <- missing_integer
  out$n_borrow_source_nt <- missing_integer
  out$borrow_weight_sum <- missing_numeric
  out$borrow_fallback <- missing_integer
  out$boundary_corrected <- missing_integer

  if (warn && any(missing_surv)) {
    warning(
      "Missing survival probabilities in ", sum(missing_surv), " studies."
    )
  }
  if (warn && any(empty_risk_set & !missing_surv)) {
    warning(
      "Empty risk sets in ", sum(empty_risk_set & !missing_surv), " studies."
    )
  }
  if (n_studies == 0L) {
    return(out)
  }

  survival_raw <- as.numeric(data[included_rows, St])
  survival <- survival_raw
  ci_lower <- as.numeric(data[included_rows, LCL])
  ci_upper <- as.numeric(data[included_rows, UCL])
  sample_size <- as.numeric(data[included_rows, n])

  risk_set <- if (is.null(nt)) {
    rep(NA_real_, n_studies)
  } else {
    as.numeric(data[included_rows, nt])
  }
  event_count <- if (is.null(ne)) {
    rep(NA_real_, n_studies)
  } else {
    as.numeric(data[included_rows, ne])
  }
  p_r <- if (is.null(p)) {
    rep(NA_real_, n_studies)
  } else {
    as.numeric(data[included_rows, p])
  }

  if (percent_scale) {
    survival_raw <- survival_raw / 100
    survival <- survival / 100
    ci_lower <- ci_lower / 100
    ci_upper <- ci_upper / 100
    p_r <- p_r / 100
  }

  # Derive missing overall event proportions from available event counts.
  missing_p_r <- is.na(p_r) & !is.na(event_count) &
    !is.na(sample_size) & sample_size > 0
  p_r[missing_p_r] <- event_count[missing_p_r] / sample_size[missing_p_r]

  if (any(survival < 0 | survival > 1, na.rm = TRUE)) {
    stop("St must be in [0, 1].")
  }
  if (any(ci_lower < 0 | ci_lower > 1, na.rm = TRUE)) {
    stop("LCL must be in [0, 1].")
  }
  if (any(ci_upper < 0 | ci_upper > 1, na.rm = TRUE)) {
    stop("UCL must be in [0, 1].")
  }
  if (any(p_r < 0 | p_r > 1, na.rm = TRUE)) {
    stop("p must be in [0, 1].")
  }
  if (any(event_count > sample_size, na.rm = TRUE)) {
    stop("ne must be <= n.")
  }
  if (any(risk_set > sample_size, na.rm = TRUE)) {
    stop("nt must be <= n.")
  }

  is_one <- !is.na(survival_raw) & survival_raw == 1
  is_zero <- !is.na(survival_raw) & survival_raw == 0
  boundary <- is_one | is_zero

  # Holding the censoring count fixed, c pseudo-events give
  # n_tilde = n_t - c and S_tilde = 1 - 2c / (n + n_t).
  # If n_t is missing, apply the correction after selecting p_r or p_rt.
  if (any(is_one)) {
    if (boundary_method == "pseudo_event") {
      if (any(is.na(sample_size[is_one])) || any(sample_size[is_one] <= cc)) {
        stop("A valid n is required for boundary correction when St == 1.")
      }

      observed_boundary <- is_one & is.finite(risk_set)
      if (any(observed_boundary)) {
        initial_risk_set <- risk_set[observed_boundary]
        survival[observed_boundary] <- 1 -
          2 * cc / (sample_size[observed_boundary] + initial_risk_set)
        risk_set[observed_boundary] <- initial_risk_set - cc
      }
    } else {
      survival[is_one] <- fixed_surv
      full_risk_set <- is_one & !is.na(risk_set) &
        abs(risk_set - sample_size) < sqrt(.Machine$double.eps)
      risk_set[full_risk_set] <- sample_size[full_risk_set] - 1
    }

    ci_lower[is_one] <- NA_real_
    ci_upper[is_one] <- NA_real_
    if (warn) {
      warning(
        "Applying the selected boundary method to ", sum(is_one),
        " studies with survival probability 1."
      )
    }
  }

  # Use the fixed 0.01 replacement at the lower boundary.
  if (any(is_zero)) {
    survival[is_zero] <- 0.01
    ci_lower[is_zero] <- NA_real_
    ci_upper[is_zero] <- NA_real_
    if (warn) {
      warning(paste("St for", sum(is_zero), "studies are 0; replaced by 0.01."))
    }
  }

  ci_scale <- if (is.null(methodvar)) {
    rep(NA_character_, n_studies)
  } else {
    as.character(data[included_rows, methodvar])
  }

  # The closed form of the Greenwood sum also allows fractional risk sets.
  .GreenwoodFactor <- function(n_rt, n_r) {
    if (
      !is.finite(n_rt) || !is.finite(n_r) ||
        n_rt <= 1 || n_r <= 1 || n_rt >= n_r
    ) {
      return(NA_real_)
    }
    risk_set_factor <- 1 / n_rt - 1 / n_r
    if (!is.finite(risk_set_factor) || risk_set_factor <= 0) {
      return(NA_real_)
    }
    return(risk_set_factor)
  }

  # Equation (7) estimates the time-specific event proportion.
  .EstimatePrt <- function(s_rt, n_rt, n_r) {
    if (
      !is.finite(s_rt) || !is.finite(n_rt) || !is.finite(n_r) ||
        n_rt <= 0 || n_rt >= n_r
    ) {
      return(NA_real_)
    }
    denominator <- (n_r - n_rt) * (1 + s_rt)
    if (!is.finite(denominator) || denominator <= 0) {
      return(NA_real_)
    }
    p_rt <- (n_r + n_rt) * (1 - s_rt) / denominator
    if (!is.finite(p_rt)) {
      return(NA_real_)
    }
    return(p_rt)
  }

  # Equation (8) estimates the risk-set size from the event proportion.
  .EstimateNt <- function(s_rt, p_rt, n_r) {
    if (!is.finite(s_rt) || !is.finite(p_rt) || !is.finite(n_r)) {
      return(NA_real_)
    }
    denominator <- (p_rt - 1) * s_rt + p_rt + 1
    if (
      !is.finite(denominator) || abs(denominator) < sqrt(.Machine$double.eps)
    ) {
      return(NA_real_)
    }
    n_rt <- n_r * ((p_rt + 1) * s_rt + p_rt - 1) / denominator
    if (!is.finite(n_rt)) {
      return(NA_real_)
    }
    return(n_rt)
  }

  .ClipPrt <- function(p_rt) {
    if (!is.finite(p_rt)) {
      return(NA_real_)
    }
    if (p_rt > 1) {
      p_rt <- 1
    }
    if (p_rt < 0) {
      p_rt <- 0.01
    }
    return(p_rt)
  }

  .SymmetryScore <- function(s_rt, lcl, ucl) {
    scores <- rep(Inf, 3)

    # Log-log scale.
    if (s_rt > 0 && s_rt < 1 && lcl > 0 && lcl < 1 && ucl > 0 && ucl < 1) {
      numerator <- log(-log(lcl)) - log(-log(s_rt))
      denominator <- log(-log(s_rt)) - log(-log(ucl))
      if (
        is.finite(numerator) && is.finite(denominator) && abs(denominator) > 0
      ) {
        scores[1] <- abs(numerator / denominator - 1)
      }
    }

    # Log scale.
    if (s_rt > 0 && lcl > 0 && ucl > 0) {
      numerator <- log(ucl) - log(s_rt)
      denominator <- log(s_rt) - log(lcl)
      if (
        is.finite(numerator) && is.finite(denominator) && abs(denominator) > 0
      ) {
        scores[2] <- abs(numerator / denominator - 1)
      }
    }

    # Untransformed scale.
    numerator <- ucl - s_rt
    denominator <- s_rt - lcl
    if (
      is.finite(numerator) && is.finite(denominator) && abs(denominator) > 0
    ) {
      scores[3] <- abs(numerator / denominator - 1)
    }
    return(scores)
  }

  # Derive SEs from usable reported confidence intervals.
  ci_ok <- rep(FALSE, n_studies)
  se_ci <- rep(NA_real_, n_studies)
  p_rt_ci <- rep(NA_real_, n_studies)
  donor_p_rt <- rep(NA_real_, n_studies)

  for (r in seq_len(n_studies)) {
    if (boundary[r]) {
      next
    }
    s_rt <- survival[r]
    lcl <- ci_lower[r]
    ucl <- ci_upper[r]
    if (is.na(lcl) || is.na(ucl)) {
      next
    }

    ci_method <- ci_scale[r]
    if (!is.na(ci_method) && !(ci_method %in% ci_methods)) {
      ci_method <- NA_character_
    }
    if (is.na(ci_method)) {
      scores <- .SymmetryScore(s_rt, lcl, ucl)
      best <- which.min(scores)
      if (
        length(best) == 1L && is.finite(scores[best]) &&
          scores[best] <= symmety_lim
      ) {
        ci_method <- ci_methods[best]
      }
    }
    if (is.na(ci_method)) {
      next
    }

    z_975 <- stats::qnorm(0.975)
    se_log <- NA_real_
    if (ci_method == "log-log" && lcl > 0 && lcl < 1 && ucl > 0 && ucl < 1) {
      se_log <- (log(-log(lcl)) - log(-log(ucl))) / (2 * z_975) * abs(log(s_rt))
    }
    if (ci_method == "log" && lcl > 0 && ucl > 0) {
      se_log <- (log(ucl) - log(lcl)) / (2 * z_975)
    }
    if (ci_method == "plain") {
      se_log <- (ucl - lcl) / (2 * z_975 * s_rt)
    }
    if (!is.finite(se_log) || se_log < 0) {
      next
    }

    ci_ok[r] <- TRUE
    ci_scale[r] <- ci_method

    if (method == "log-log") {
      se_ci[r] <- se_log / abs(log(s_rt))
    }
    if (method == "log") {
      se_ci[r] <- se_log
    }
    if (method == "plain") {
      se_ci[r] <- se_log * s_rt
    }

    greenwood_factor <- .GreenwoodFactor(risk_set[r], sample_size[r])
    if (is.finite(greenwood_factor)) {
      p_rt_ci[r] <- .ClipPrt(se_log^2 / greenwood_factor)
    }
  }

  # An observed risk set provides donor information even without a CI.
  # Use an effective donor risk-set size of at least 2.
  donor_risk_set <- risk_set
  small_risk_set <- is.finite(donor_risk_set) & donor_risk_set < 2
  donor_risk_set[small_risk_set] <- 2

  for (r in seq_len(n_studies)) {
    if (is_zero[r]) {
      next
    }
    donor_p_rt[r] <- .ClipPrt(
      .EstimatePrt(survival[r], donor_risk_set[r], sample_size[r])
    )
  }

  # Weight each donor by the denominator of its time-specific proportion.
  borrow_weights <- sample_size - donor_risk_set
  usable_donor <- is.finite(donor_p_rt) & is.finite(borrow_weights) &
    borrow_weights > 0

  p_rt_borrow <- if (any(usable_donor)) {
    stats::weighted.mean(
      donor_p_rt[usable_donor],
      w = borrow_weights[usable_donor]
    )
  } else {
    NA_real_
  }
  p_rt_borrow <- .ClipPrt(p_rt_borrow)
  n_donors <- sum(usable_donor)
  borrow_weight_sum <- sum(borrow_weights[usable_donor])

  transformed_survival <- rep(NA_real_, n_studies)
  transformed_se <- rep(NA_real_, n_studies)
  p_rt_used <- rep(NA_real_, n_studies)
  imputed <- rep(NA_integer_, n_studies)
  nt_used <- risk_set
  survival_used <- survival
  prt_source <- rep(NA_character_, n_studies)
  nt_source <- ifelse(is.na(risk_set), NA_character_, "observed")
  fallback_used <- rep(0L, n_studies)

  for (r in seq_len(n_studies)) {
    s_rt <- survival[r]
    n_r <- sample_size[r]
    n_rt <- risk_set[r]

    # Use the SE derived from the reported CI if one was obtained.
    if (ci_ok[r]) {
      if (method == "log-log") {
        transformed_survival[r] <- log(-log(s_rt))
      }
      if (method == "log") {
        transformed_survival[r] <- log(s_rt)
      }
      if (method == "plain") {
        transformed_survival[r] <- s_rt
      }
      transformed_se[r] <- se_ci[r]
      imputed[r] <- 0L
      if (is.finite(p_rt_ci[r])) {
        p_rt_used[r] <- p_rt_ci[r]
        prt_source[r] <- "CI+nt"
      }
      next
    }

    imputed[r] <- 1L
    if (!is.finite(n_r)) {
      next
    }

    # Select an event proportion for a missing risk-set size.
    p_for_risk_set <- NA_real_
    risk_set_source <- NA_character_
    if (!is.finite(n_rt)) {
      if (nt_method == "pr") {
        if (is.finite(p_r[r])) {
          p_for_risk_set <- p_r[r]
          risk_set_source <- "pr"
        }
      } else {
        if (is.finite(p_rt_borrow)) {
          p_for_risk_set <- p_rt_borrow
          risk_set_source <- "borrowed"
        } else if (borrow_fallback == "pr" && is.finite(p_r[r])) {
          p_for_risk_set <- p_r[r]
          risk_set_source <- "pr_fallback"
          fallback_used[r] <- 1L
        }
      }

      if (is.finite(p_for_risk_set)) {
        if (is_one[r] && boundary_method == "pseudo_event") {
          # From p = c / (n - n_tilde), obtain n_tilde and substitute it
          # into the life-table expression for S_tilde.
          if (p_for_risk_set > 0) {
            n_rt <- n_r - cc / p_for_risk_set
            survival_denominator <- 2 * n_r + cc - cc / p_for_risk_set
            if (is.finite(survival_denominator) && survival_denominator > 0) {
              s_rt <- 1 - 2 * cc / survival_denominator
            } else {
              s_rt <- NA_real_
            }
          }
        } else {
          n_rt <- .EstimateNt(s_rt, p_for_risk_set, n_r)
        }
        nt_source[r] <- risk_set_source
      }
    }

    if (!is.finite(s_rt) || s_rt <= 0 || s_rt >= 1 || !is.finite(n_rt)) {
      next
    }

    upper_nt <- n_r - 1
    if (is_one[r] && boundary_method == "pseudo_event") {
      upper_nt <- n_r - cc
    }
    n_rt <- max(2, n_rt)
    n_rt <- min(upper_nt, n_rt)
    nt_used[r] <- n_rt
    survival_used[r] <- s_rt

    if (method == "log-log") {
      transformed_survival[r] <- log(-log(s_rt))
    }
    if (method == "log") {
      transformed_survival[r] <- log(s_rt)
    }
    if (method == "plain") {
      transformed_survival[r] <- s_rt
    }

    # Recompute the time-specific proportion using the effective risk set.
    p_rt <- .ClipPrt(.EstimatePrt(s_rt, n_rt, n_r))
    greenwood_factor <- .GreenwoodFactor(n_rt, n_r)
    if (!is.finite(p_rt) || !is.finite(greenwood_factor)) {
      next
    }

    eta <- greenwood_factor * p_rt
    if (!is.finite(eta) || eta < 0) {
      next
    }

    if (method == "log-log") {
      transformed_se[r] <- sqrt(eta) / abs(log(s_rt))
    }
    if (method == "log") {
      transformed_se[r] <- sqrt(eta)
    }
    if (method == "plain") {
      transformed_se[r] <- sqrt(eta) * s_rt
    }

    p_rt_used[r] <- p_rt
    if (is.na(prt_source[r])) {
      if (
        !is.na(nt_source[r]) &&
          nt_source[r] %in% c("borrowed", "pr", "pr_fallback")
      ) {
        prt_source[r] <- nt_source[r]
      } else {
        prt_source[r] <- "St+nt"
      }
    }
  }

  out$St_used[included_rows] <- survival_used
  out$tr_St[included_rows] <- transformed_survival
  out$tr_SE[included_rows] <- transformed_se
  out$prt[included_rows] <- p_rt_used
  out$imputed[included_rows] <- imputed
  out$nt_used[included_rows] <- nt_used
  out$prt_source[included_rows] <- prt_source
  out$nt_source[included_rows] <- nt_source
  out$prt_borrow[included_rows] <- p_rt_borrow
  out$n_borrow_source[included_rows] <- n_donors
  out$n_borrow_source_ci[included_rows] <- 0L
  out$n_borrow_source_nt[included_rows] <- n_donors
  out$borrow_weight_sum[included_rows] <- borrow_weight_sum
  out$borrow_fallback[included_rows] <- fallback_used
  out$boundary_corrected[included_rows] <- as.integer(boundary)

  return(out)
}
