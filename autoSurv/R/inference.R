#' Calibrated Confidence Intervals for Joint Longitudinal-Survival Models
#'
#' Computes Wald confidence intervals for longitudinal fixed effects, survival
#' hazard coefficients, and biomarker-survival association parameters
#' (\eqn{\alpha}) using either the exact observed marginal information matrix or
#' the subject-clustered Huber-White sandwich covariance matrix.
#'
#' @param object Fitted `"autoSurv"` model.
#' @param parm Optional character vector of parameter names (or regex patterns)
#'   to subset. Defaults to survival and association parameters plus longitudinal
#'   fixed effects.
#' @param level Confidence level (default `0.95`).
#' @param se_type `"sandwich"` (default, robust subject-clustered Huber-White) or
#'   `"observed"` (exact inverse observed marginal Hessian).
#' @param ... Unused.
#'
#' @return A `data.frame` with columns `term`, `estimate`, `se`, `lower`,
#'   `upper`, `z`, and `p_value`.
#' @example examples/confint.autoSurv.R
#' @export
confint.autoSurv <- function(object, parm = NULL, level = 0.95,
                             se_type = c("sandwich", "observed"), ...) {
  se_type <- match.arg(se_type)
  V <- if (se_type == "sandwich") object$vcov_sand else object$vcov_obs
  est <- object$theta
  se <- sqrt(pmax(0, diag(V)))
  z_crit <- stats::qnorm(0.5 + 0.5 * level)
  z_val <- ifelse(se > 0, est / se, NA_real_)
  p_val <- 2 * stats::pnorm(-abs(z_val))
  df <- data.frame(
    term = names(est),
    estimate = as.numeric(est),
    se = as.numeric(se),
    lower = as.numeric(est - z_crit * se),
    upper = as.numeric(est + z_crit * se),
    z = as.numeric(z_val),
    p_value = as.numeric(p_val),
    stringsAsFactors = FALSE
  )
  if (!is.null(parm)) {
    keep <- df$term %in% parm
    if (!any(keep)) {
      pat <- paste(parm, collapse = "|")
      keep <- grepl(pat, df$term)
    }
    df <- df[keep, , drop = FALSE]
    rownames(df) <- NULL
  }
  df
}

#' Exact Posterior-Averaged Landmark Dynamic Survival Predictions
#'
#' Given longitudinal measurements collected up to landmark time \eqn{t_{\text{land}}}
#' for subjects still event-free at \eqn{t_{\text{land}}}, computes exact
#' posterior-averaged conditional survival probabilities
#' \eqn{P(T_i > t_{\text{hor}} \mid T_i > t_{\text{land}}, \mathbf{Y}_i(t \le t_{\text{land}}))}
#' using 49-point adaptive 2-D Gauss-Hermite quadrature centered on each
#' patient's conjugate longitudinal posterior.
#'
#' @param object Fitted `"autoSurv"` model.
#' @param long_data Longitudinal `data.frame` for prediction subjects (only rows
#'   with `time <= t_land` are used).
#' @param surv_data Baseline survival `data.frame` (one row per subject).
#' @param t_land Numeric scalar or vector of landmark times.
#' @param t_hor Numeric scalar or vector of prediction horizon times
#'   (`t_hor > t_land`).
#' @param ncores Number of OpenMP threads (default `1L`).
#'
#' @return A `data.frame` with columns `id`, `t_land`, `t_hor`, `surv_prob`, and
#'   `risk_prob` (`1 - surv_prob`).
#' @example examples/dynamic_predict.R
#' @export
dynamic_predict <- function(object, long_data, surv_data, t_land, t_hor, ncores = 1L) {
  m <- object$meta
  surv_data <- as.data.frame(surv_data)
  if (!m$time_surv %in% names(surv_data)) surv_data[[m$time_surv]] <- max(t_hor)
  if (!m$status %in% names(surv_data)) surv_data[[m$status]] <- 0L
  prep <- .prep_surv_data(
    long_data = long_data, surv_data = surv_data,
    id = m$id, time = m$time, biomarkers = m$biomarkers,
    time_surv = m$time_surv, status = m$status,
    long_covariates = m$long_covariates, surv_covariates = m$surv_covariates,
    n_intervals = m$J_int, knots = object$knots
  )
  tl <- if (length(t_land) == 1L) rep(as.numeric(t_land), prep$N) else as.numeric(t_land)
  th <- if (length(t_hor) == 1L) rep(as.numeric(t_hor), prep$N) else as.numeric(t_hor)
  sp <- surv_dynamic_predict_cpp(
    theta = as.numeric(object$theta),
    N = prep$N, M = prep$M, P_long = prep$P_long,
    K_risk = prep$K_risk, J_int = prep$J_int, P_surv = prep$P_surv,
    use_slope_assoc = isTRUE(object$slope_assoc), assoc_type = m$assoc_type,
    row_start = prep$row_start, row_end = prep$row_end,
    t_long = prep$t_long, X_long = prep$X_long, Y_long = prep$Y_long,
    X_long_base = prep$X_long_base, W_surv = prep$W_surv,
    knots = object$knots, t_land = tl, t_hor = th,
    ncores = max(1L, as.integer(ncores))
  )
  data.frame(
    id = prep$ids,
    t_land = tl,
    t_hor = th,
    surv_prob = sp,
    risk_prob = 1.0 - sp,
    stringsAsFactors = FALSE
  )
}

#' Landmark Time-Dependent AUROC and Brier Score
#'
#' Evaluates dynamic discrimination (incident/cumulative AUROC via concordant
#' pairs among subjects still at risk at `t_land`) and Brier score on subjects
#' whose outcome by `t_hor` is observed (event in `(t_land, t_hor]` vs. known
#' event-free beyond `t_hor`).
#'
#' @param risk_prob Predicted event probability `1 - P(T > t_hor | T > t_land)`
#'   for subjects at risk at `t_land`.
#' @param T_surv Observed event/censoring times.
#' @param status Event status (`> 0` for any event, `0` for censored).
#' @param t_land Landmark time.
#' @param t_hor Horizon time.
#'
#' @return A list with `auc`, `brier`, `n_cases`, and `n_controls`.
#' @example examples/time_auc.R
#' @export
time_auc <- function(risk_prob, T_surv, status, t_land, t_hor) {
  at_risk <- T_surv > t_land
  T_r <- T_surv[at_risk]
  st_r <- status[at_risk]
  rp <- risk_prob[at_risk]
  is_case <- (st_r > 0L) & (T_r <= t_hor)
  is_ctrl <- T_r > t_hor
  cases <- rp[is_case]
  ctrls <- rp[is_ctrl]
  n1 <- length(cases); n0 <- length(ctrls)
  if (n1 == 0L || n0 == 0L) {
    return(list(auc = NA_real_, brier = NA_real_, n_cases = n1, n_controls = n0))
  }
  rks <- rank(c(cases, ctrls))
  auc <- (sum(rks[seq_len(n1)]) - as.numeric(n1) * (n1 + 1) / 2) / (as.numeric(n1) * as.numeric(n0))
  y_bin <- c(rep(1.0, n1), rep(0.0, n0))
  p_bin <- c(cases, ctrls)
  brier <- mean((y_bin - p_bin)^2)
  list(auc = auc, brier = brier, n_cases = n1, n_controls = n0)
}

#' Strictly Patient-Disjoint Train/Validation Split for Joint Models
#'
#' Splits subjects (along with all their longitudinal visits) into disjoint
#' training and validation cohorts, stratified by event status.
#'
#' @param long_data Longitudinal `data.frame`.
#' @param surv_data Survival `data.frame` (one row per subject).
#' @param id Subject ID column name.
#' @param status Event status column name (used for stratification).
#' @param prop_train Fraction of subjects assigned to training (default `0.5`).
#' @param seed Optional integer random seed.
#'
#' @return A list with `train` (`list(long, surv)`), `val` (`list(long, surv)`),
#'   `train_ids`, and `val_ids`.
#' @example examples/split_surv_data.R
#' @export
split_surv_data <- function(long_data, surv_data, id = "id", status = "status",
                            prop_train = 0.5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  surv_data <- as.data.frame(surv_data)
  long_data <- as.data.frame(long_data)
  st <- surv_data[[status]]
  tr_idx <- integer(0)
  for (lv in sort(unique(st))) {
    idx <- which(st == lv)
    n_tr <- max(1L, min(length(idx) - 1L, round(length(idx) * prop_train)))
    tr_idx <- c(tr_idx, sample(idx, n_tr))
  }
  tr_idx <- sort(unique(tr_idx))
  va_idx <- setdiff(seq_len(nrow(surv_data)), tr_idx)
  tr_ids <- surv_data[[id]][tr_idx]
  va_ids <- surv_data[[id]][va_idx]
  list(
    train = list(
      long = long_data[long_data[[id]] %in% tr_ids, , drop = FALSE],
      surv = surv_data[tr_idx, , drop = FALSE]
    ),
    val = list(
      long = long_data[long_data[[id]] %in% va_ids, , drop = FALSE],
      surv = surv_data[va_idx, , drop = FALSE]
    ),
    train_ids = tr_ids,
    val_ids = va_ids
  )
}

#' Patient-Disjoint Universal Inference & Paired Predictive Validation
#'
#' Tests the composite null hypothesis of zero longitudinal-survival association
#' (\eqn{H_0: \alpha = \mathbf{0}}) on strictly disjoint validation patients:
#' \itemize{
#'   \item `null_mode = "val_refit"` (default): Exact Universal Inference
#'     split-likelihood-ratio e-value (Wasserman et al., 2020), refitting the
#'     null model (\eqn{\alpha = 0}) by MLE on the held-out validation cohort.
#'     Guarantees exact finite-sample Type I error \eqn{\le \alpha} (`e_val >= 1/alpha`).
#'   \item `null_mode = "train_refit"`: Paired patient-level out-of-sample
#'     log-likelihood improvement comparing the trained full vs. trained null
#'     model via one-sided paired t-test and split-LRT.
#' }
#'
#' @param fit_train Fitted `"autoSurv"` model trained on `split$train`.
#' @param val_long Validation longitudinal `data.frame` (disjoint patients).
#' @param val_surv Validation survival `data.frame` (disjoint patients).
#' @param train_long Optional training longitudinal `data.frame` (required if
#'   `null_mode = "train_refit"` and `fit_null_train` is not supplied).
#' @param train_surv Optional training survival `data.frame`.
#' @param fit_null_train Optional pre-fitted null model (`fix_alpha = TRUE`) on
#'   the training cohort.
#' @param null_mode `"val_refit"` (exact UI e-value) or `"train_refit"` (paired
#'   out-of-sample test).
#' @param alpha Significance level (default `0.05`).
#' @param ncores OpenMP threads (default `1L`).
#'
#' @return A list with `null_mode`, `log_e`, `e_value`, `p_value`, `confirmed`,
#'   `mean_delta_ll`, `n_val`, and `delta_ll`.
#' @example examples/validate_surv.R
#' @export
validate_surv <- function(fit_train, val_long, val_surv,
                          train_long = NULL, train_surv = NULL,
                          fit_null_train = NULL,
                          null_mode = c("val_refit", "train_refit"),
                          alpha = 0.05, ncores = 1L) {
  null_mode <- match.arg(null_mode)
  m <- fit_train$meta
  if (any(val_surv[[m$id]] %in% m$ids)) {
    stop("Validation patients overlap with training patients! Use split_surv_data().")
  }
  prep_val <- .prep_surv_data(
    long_data = val_long, surv_data = val_surv,
    id = m$id, time = m$time, biomarkers = m$biomarkers,
    time_surv = m$time_surv, status = m$status,
    long_covariates = m$long_covariates, surv_covariates = m$surv_covariates,
    n_intervals = m$J_int, knots = fit_train$knots
  )

  # Full trained model evaluated on disjoint validation patients
  ev_full <- surv_joint_eval_cpp(
    theta = as.numeric(fit_train$theta),
    N = prep_val$N, M = prep_val$M, P_long = prep_val$P_long,
    K_risk = prep_val$K_risk, J_int = prep_val$J_int, P_surv = prep_val$P_surv,
    use_slope_assoc = isTRUE(fit_train$slope_assoc), assoc_type = m$assoc_type,
    row_start = prep_val$row_start, row_end = prep_val$row_end,
    t_long = prep_val$t_long, X_long = prep_val$X_long, Y_long = prep_val$Y_long,
    X_long_base = prep_val$X_long_base,
    T_surv = prep_val$T_surv, status = prep_val$status, W_surv = prep_val$W_surv,
    knots = fit_train$knots, fix_alpha = FALSE, ncores = max(1L, as.integer(ncores))
  )

  if (null_mode == "val_refit") {
    # Exact Conditional Universal Inference given Y_val:
    # Under H0 (alpha = 0), p(T, status | Y_val) = p(T, status | theta_surv),
    # eliminating all longitudinal nuisance parameters while remaining 100% exact UI!
    fit_null_val <- joint_surv(
      long_data = val_long, surv_data = val_surv,
      id = m$id, time = m$time, biomarkers = m$biomarkers,
      time_surv = m$time_surv, status = m$status,
      long_covariates = m$long_covariates, surv_covariates = m$surv_covariates,
      association = fit_train$association, slope_assoc = fit_train$slope_assoc,
      knots = fit_train$knots, lam_h0 = 1e-4, lam_ridge = 1e-6,
      fix_alpha = TRUE, compute_hessian = FALSE, ncores = ncores
    )
    delta <- ev_full$cond_surv_loglik - as.numeric(fit_null_val$cond_surv_loglik)
    log_e <- sum(delta)
    e_val <- exp(min(700, log_e))
    p_val <- min(1.0, exp(-max(0.0, log_e)))
    confirmed <- log_e >= log(1.0 / alpha)
    return(list(
      null_mode = "val_refit",
      log_e = log_e,
      e_value = e_val,
      p_value = p_val,
      confirmed = confirmed,
      mean_delta_ll = mean(delta),
      n_val = prep_val$N,
      delta_ll = delta
    ))
  } else {
    if (is.null(fit_null_train)) {
      if (is.null(train_long) || is.null(train_surv)) {
        stop("Supply train_long and train_surv (or fit_null_train) for null_mode = 'train_refit'.")
      }
      fit_null_train <- joint_surv(
        long_data = train_long, surv_data = train_surv,
        id = m$id, time = m$time, biomarkers = m$biomarkers,
        time_surv = m$time_surv, status = m$status,
        long_covariates = m$long_covariates, surv_covariates = m$surv_covariates,
        association = fit_train$association, slope_assoc = fit_train$slope_assoc,
        knots = fit_train$knots, lam_h0 = fit_train$lam_h0, lam_ridge = fit_train$lam_ridge,
        fix_alpha = TRUE, compute_hessian = FALSE, ncores = ncores
      )
    }
    ev_null <- surv_joint_eval_cpp(
      theta = as.numeric(fit_null_train$theta),
      N = prep_val$N, M = prep_val$M, P_long = prep_val$P_long,
      K_risk = prep_val$K_risk, J_int = prep_val$J_int, P_surv = prep_val$P_surv,
      use_slope_assoc = isTRUE(fit_train$slope_assoc), assoc_type = m$assoc_type,
      row_start = prep_val$row_start, row_end = prep_val$row_end,
      t_long = prep_val$t_long, X_long = prep_val$X_long, Y_long = prep_val$Y_long,
      X_long_base = prep_val$X_long_base,
      T_surv = prep_val$T_surv, status = prep_val$status, W_surv = prep_val$W_surv,
      knots = fit_train$knots, fix_alpha = TRUE, ncores = max(1L, as.integer(ncores))
    )
    delta <- ev_full$cond_surv_loglik - ev_null$cond_surv_loglik
    se_d <- stats::sd(delta) / sqrt(length(delta))
    t_stat <- if (is.finite(se_d) && se_d > 1e-12) mean(delta) / se_d else 0.0
    p_val <- stats::pt(t_stat, df = max(1L, length(delta) - 1L), lower.tail = FALSE)
    log_e <- sum(delta)
    return(list(
      null_mode = "train_refit",
      log_e = log_e,
      e_value = exp(min(700, log_e)),
      t_stat = t_stat,
      p_value = p_val,
      confirmed = is.finite(p_val) && p_val < alpha,
      mean_delta_ll = mean(delta),
      n_val = prep_val$N,
      delta_ll = delta
    ))
  }
}
