#' Fast Multivariate Joint Longitudinal-Survival & Competing-Risks Models
#'
#' Fits exact marginalised joint models linking \eqn{M \ge 1} longitudinal
#' biomarkers (sharing a correlated random intercept and random slope) to one or
#' more competing time-to-event risks via a piecewise-exponential baseline hazard
#' with Fellner-Schall REML smoothness calibration. Exact Gaussian-conjugate
#' adaptive 2-D Gauss-Hermite quadrature (49 tensor nodes centered on each
#' patient's closed-form longitudinal posterior) and analytical Fisher-identity
#' gradients run in compiled C++17 OpenMP L-BFGS to full convergence.
#'
#' @param long_data A `data.frame` of repeated longitudinal measurements.
#' @param surv_data A `data.frame` with one row per subject containing survival
#'   time, event status, and baseline survival covariates.
#' @param id Character name of the subject identifier column present in both
#'   `long_data` and `surv_data`.
#' @param time Character name of the longitudinal visit-time column in
#'   `long_data`.
#' @param biomarkers Character vector of \eqn{M \ge 1} longitudinal outcome
#'   column names in `long_data` (missing entries `NA` are natively skipped).
#' @param time_surv Character name of the event/censoring time column in
#'   `surv_data`.
#' @param status Character name of the integer event indicator column in
#'   `surv_data` (`0` = right-censored, `1..K` = competing event types).
#' @param long_covariates Optional character vector of baseline covariates in
#'   `long_data` (default `NULL`; intercept and visit time are always included).
#' @param surv_covariates Optional character vector of baseline survival
#'   covariates in `surv_data` (default `NULL`).
#' @param association Character: `"current_value"` (default; links survival
#'   hazard to the noise-free primary biomarker trajectory \eqn{m_{i,1}(t) =
#'   \mu_{i,1}(t) + b_{i,0} + b_{i,1} t}) or `"shared_re"` (links directly to
#'   the centred latent trajectory \eqn{b_{i,0} + b_{i,1} t}).
#' @param slope_assoc Logical; if `TRUE`, additionally includes the latent
#'   progression slope \eqn{m'_{i,1}(t)} (or \eqn{b_{i,1}}) in the hazard
#'   predictor (default `FALSE`).
#' @param n_intervals Integer number of piecewise-exponential baseline-hazard
#'   intervals (default `5L`, knots placed at event-time quantiles).
#' @param knots Optional explicit numeric vector of interval boundary knots of
#'   length `n_intervals + 1` (starting at `0`).
#' @param lam_h0 Numeric smoothness penalty on adjacent log baseline hazards, or
#'   `"reml"` (default) for automatic Fellner-Schall REML calibration.
#' @param lam_ridge Mild ridge regularisation for numerical stability (default
#'   `1e-4`).
#' @param fix_alpha Logical; if `TRUE`, constrains all longitudinal-survival
#'   association parameters \eqn{\alpha = 0} (used for null models in
#'   [validate_surv()]).
#' @param compute_hessian Logical; compute observed Hessian and Huber-White
#'   sandwich covariance matrix (default `TRUE`).
#' @param max_iter Maximum L-BFGS iterations (default `250L`).
#' @param tol Convergence tolerance on maximum gradient magnitude (default `1e-5`).
#' @param ncores Number of OpenMP threads (default `1L`).
#'
#' @return An object of class `"autoSurv"` containing parameter estimates,
#'   exact observed and subject-clustered Huber-White sandwich covariances,
#'   posterior random effects, knots, log-likelihood, and convergence diagnostics.
#' @example examples/joint_surv.R
#'
#' @useDynLib autoSurv, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats coef lm quantile residuals var qnorm pnorm rnorm rexp runif
#'   setNames
#' @export
joint_surv <- function(long_data, surv_data,
                       id = "id", time = "time", biomarkers = "y",
                       time_surv = "T_surv", status = "status",
                       long_covariates = NULL, surv_covariates = NULL,
                       association = c("current_value", "shared_re"),
                       slope_assoc = FALSE,
                       n_intervals = 5L,
                       knots = NULL,
                       lam_h0 = "reml",
                       lam_ridge = 1e-4,
                       fix_alpha = FALSE,
                       compute_hessian = TRUE,
                       max_iter = 250L,
                       tol = 1e-5,
                       ncores = 1L) {
  t0 <- proc.time()[["elapsed"]]
  association <- match.arg(association)
  if (is.null(ncores)) ncores <- .hpc_available_cores()
  ncores <- max(1L, as.integer(ncores))
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(ncores), openmp = ncores)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)
  assoc_type <- if (association == "current_value") 0L else 1L

  prep <- .prep_surv_data(
    long_data = long_data, surv_data = surv_data,
    id = id, time = time, biomarkers = biomarkers,
    time_surv = time_surv, status = status,
    long_covariates = long_covariates, surv_covariates = surv_covariates,
    n_intervals = n_intervals, knots = knots
  )

  theta_init <- .init_joint_theta(prep, slope_assoc = isTRUE(slope_assoc),
                                  fix_alpha = isTRUE(fix_alpha))
  par_names <- .joint_param_names(prep, slope_assoc = isTRUE(slope_assoc))

  reml_mode <- is.character(lam_h0) && identical(tolower(lam_h0), "reml")
  lam_cur <- if (reml_mode) 1.0 else as.numeric(lam_h0)

  n_outer <- if (reml_mode && prep$J_int >= 3L) 3L else 1L
  fit_cpp <- NULL
  for (outer in seq_len(n_outer)) {
    need_h <- isTRUE(compute_hessian) || (outer < n_outer)
    fit_cpp <- surv_joint_lbfgs_cpp(
      theta_init = theta_init,
      N = prep$N, M = prep$M, P_long = prep$P_long,
      K_risk = prep$K_risk, J_int = prep$J_int, P_surv = prep$P_surv,
      use_slope_assoc = isTRUE(slope_assoc), assoc_type = assoc_type,
      row_start = prep$row_start, row_end = prep$row_end,
      t_long = prep$t_long, X_long = prep$X_long, Y_long = prep$Y_long,
      X_long_base = prep$X_long_base,
      T_surv = prep$T_surv, status = prep$status, W_surv = prep$W_surv,
      knots = prep$knots,
      lam_h0_smooth = lam_cur, lam_ridge = lam_ridge,
      fix_alpha = isTRUE(fix_alpha), compute_hessian = need_h,
      max_iter = as.integer(max_iter), tol = tol,
      ncores = max(1L, as.integer(ncores))
    )
    theta_init <- fit_cpp$theta
    if (reml_mode && outer < n_outer && prep$J_int >= 3L) {
      lam_new <- .update_reml_h0(fit_cpp$theta, fit_cpp$H_obs, prep,
                                 slope_assoc = isTRUE(slope_assoc),
                                 lam_cur = lam_cur)
      if (abs(log(lam_new / lam_cur)) < 0.15) {
        lam_cur <- lam_new
        break
      }
      lam_cur <- lam_new
    }
  }

  D <- length(fit_cpp$theta)
  names(fit_cpp$theta) <- par_names
  V_obs <- matrix(NA_real_, D, D, dimnames = list(par_names, par_names))
  V_sand <- matrix(NA_real_, D, D, dimnames = list(par_names, par_names))
  if (isTRUE(compute_hessian)) {
    H_reg <- fit_cpp$H_obs
    if (isTRUE(fix_alpha)) {
      a_idx <- grep("^alpha_", par_names)
      if (length(a_idx) > 0L) {
        H_reg[a_idx, ] <- 0; H_reg[, a_idx] <- 0
        diag(H_reg)[a_idx] <- 1
      }
    }
    V_obs <- .safe_spd_inv(H_reg)
    V_sand <- V_obs %*% fit_cpp$Meat %*% V_obs
    V_sand <- 0.5 * (V_sand + t(V_sand))
    dimnames(V_obs) <- list(par_names, par_names)
    dimnames(V_sand) <- list(par_names, par_names)
  }

  unpacked <- .unpack_joint_theta(fit_cpp$theta, prep, slope_assoc = isTRUE(slope_assoc))
  ranef <- fit_cpp$ranef
  rownames(ranef) <- as.character(prep$ids)
  colnames(ranef) <- c("b0_intercept", "b1_slope")

  elapsed <- proc.time()[["elapsed"]] - t0
  structure(list(
    theta = fit_cpp$theta,
    vcov_obs = V_obs,
    vcov_sand = V_sand,
    longitudinal = unpacked$longitudinal,
    D_ranef = unpacked$D_ranef,
    survival = unpacked$survival,
    ranef = ranef,
    knots = prep$knots,
    lam_h0 = lam_cur,
    lam_ridge = lam_ridge,
    loglik = fit_cpp$loglik,
    subject_loglik = setNames(fit_cpp$subject_loglik, as.character(prep$ids)),
    cond_surv_loglik = setNames(fit_cpp$cond_surv_loglik, as.character(prep$ids)),
    n_iter = fit_cpp$n_iter,
    converged = fit_cpp$converged,
    max_grad = fit_cpp$max_grad,
    elapsed = elapsed,
    association = association,
    slope_assoc = isTRUE(slope_assoc),
    fix_alpha = isTRUE(fix_alpha),
    surv_frame = if (prep$N <= 20000L && prep$P_surv > 0L) as.data.frame(prep$W_surv) else NULL,
    long_frame = if (nrow(prep$X_long) <= 50000L) as.data.frame(prep$X_long[, -1L, drop = FALSE]) else NULL,
    call = match.call(),
    meta = list(
      N = prep$N, N_obs = nrow(prep$X_long), M = prep$M,
      P_long = prep$P_long, K_risk = prep$K_risk, J_int = prep$J_int,
      P_surv = prep$P_surv,
      id = id, time = time, biomarkers = biomarkers,
      time_surv = time_surv, status = status,
      long_covariates = long_covariates, surv_covariates = surv_covariates,
      long_col_names = prep$long_col_names,
      surv_col_names = prep$surv_col_names,
      ids = prep$ids, assoc_type = assoc_type
    )
  ), class = "autoSurv")
}

.prep_surv_data <- function(long_data, surv_data, id, time, biomarkers,
                            time_surv, status, long_covariates, surv_covariates,
                            n_intervals, knots = NULL) {
  surv_data <- as.data.frame(surv_data)
  long_data <- as.data.frame(long_data)
  if (!id %in% names(surv_data) || !id %in% names(long_data)) {
    stop("Subject id column '", id, "' must exist in both long_data and surv_data.")
  }
  ids <- surv_data[[id]]
  N <- nrow(surv_data)
  if (length(unique(ids)) != N) stop("surv_data must have exactly one row per subject.")

  # Order longitudinal rows by subject index in surv_data, then time
  id_map <- match(long_data[[id]], ids)
  keep <- !is.na(id_map)
  long_data <- long_data[keep, , drop = FALSE]
  id_map <- id_map[keep]
  ord <- order(id_map, long_data[[time]])
  long_data <- long_data[ord, , drop = FALSE]
  id_map <- id_map[ord]

  # Build 0-based [row_start, row_end) per subject
  row_start <- integer(N)
  row_end <- integer(N)
  tab <- tabulate(id_map, nbins = N)
  cs <- c(0L, cumsum(tab))
  row_start <- as.integer(cs[seq_len(N)])
  row_end <- as.integer(cs[seq_len(N) + 1L])

  t_long <- as.numeric(long_data[[time]])
  X_long <- cbind(Intercept = 1.0, Time = t_long)
  long_col_names <- c("(Intercept)", time)
  X_long_base <- matrix(0.0, N, 2L)
  X_long_base[, 1L] <- 1.0
  if (!is.null(long_covariates) && length(long_covariates) > 0L) {
    for (cn in long_covariates) {
      v <- as.numeric(long_data[[cn]])
      X_long <- cbind(X_long, v)
      # Per-subject baseline value (from surv_data if available, else first visit)
      if (cn %in% names(surv_data)) {
        vb <- as.numeric(surv_data[[cn]])
      } else {
        vb <- vapply(seq_len(N), function(i) {
          if (row_end[i] > row_start[i]) v[row_start[i] + 1L] else 0.0
        }, numeric(1))
      }
      X_long_base <- cbind(X_long_base, vb)
      long_col_names <- c(long_col_names, cn)
    }
  }
  colnames(X_long) <- long_col_names
  colnames(X_long_base) <- long_col_names

  Y_long <- as.matrix(long_data[, biomarkers, drop = FALSE])
  storage.mode(Y_long) <- "double"
  colnames(Y_long) <- biomarkers

  T_surv <- as.numeric(surv_data[[time_surv]])
  st <- as.integer(surv_data[[status]])
  K_risk <- max(1L, max(st, na.rm = TRUE))

  if (!is.null(surv_covariates) && length(surv_covariates) > 0L) {
    W_surv <- as.matrix(surv_data[, surv_covariates, drop = FALSE])
    storage.mode(W_surv) <- "double"
    surv_col_names <- surv_covariates
  } else {
    W_surv <- matrix(0.0, N, 0L)
    surv_col_names <- character(0)
  }

  if (is.null(knots)) {
    ev_t <- T_surv[st > 0L]
    if (length(ev_t) < 2L) ev_t <- T_surv
    probs <- seq(0, 1, length.out = as.integer(n_intervals) + 1L)
    knots <- as.numeric(quantile(ev_t, probs = probs, names = FALSE))
    knots[1L] <- 0.0
    knots[length(knots)] <- max(T_surv) * 1.001
    # Ensure strictly increasing knots
    for (j in seq(2L, length(knots))) {
      if (knots[j] <= knots[j - 1L]) knots[j] <- knots[j - 1L] + 1e-4
    }
  }
  J_int <- length(knots) - 1L

  list(
    N = N, M = ncol(Y_long), P_long = ncol(X_long),
    K_risk = K_risk, J_int = J_int, P_surv = ncol(W_surv),
    row_start = row_start, row_end = row_end,
    t_long = t_long, X_long = X_long, Y_long = Y_long,
    X_long_base = X_long_base,
    T_surv = T_surv, status = st, W_surv = W_surv,
    knots = as.numeric(knots), ids = ids,
    biomarkers = biomarkers,
    long_col_names = long_col_names, surv_col_names = surv_col_names
  )
}

.init_joint_theta <- function(prep, slope_assoc = FALSE, fix_alpha = FALSE) {
  theta <- numeric(0)
  sig_vec <- numeric(prep$M)
  # Warm-start each biomarker via OLS + empirical random-effect spread
  subj_b0 <- numeric(prep$N)
  for (m in seq_len(prep$M)) {
    ok <- !is.na(prep$Y_long[, m])
    fit_lm <- stats::lm.fit(prep$X_long[ok, , drop = FALSE], prep$Y_long[ok, m])
    b_m <- fit_lm$coefficients
    b_m[is.na(b_m)] <- 0.0
    r_m <- fit_lm$residuals
    s_m <- max(0.1, stats::sd(r_m) * 0.6)
    sig_vec[m] <- s_m
    theta <- c(theta, b_m, log(s_m))
    if (m == 1L) {
      # Approximate patient random intercept for scaling secondary biomarkers
      for (i in seq_len(prep$N)) {
        if (prep$row_end[i] > prep$row_start[i]) {
          idx <- seq.int(prep$row_start[i] + 1L, prep$row_end[i])
          ri <- prep$Y_long[idx, 1L] - as.numeric(prep$X_long[idx, , drop = FALSE] %*% b_m)
          ri <- ri[!is.na(ri)]
          if (length(ri) > 0L) subj_b0[i] <- mean(ri)
        }
      }
    } else {
      # Correlate patient mean residual of biomarker m with biomarker 1
      sb_m <- numeric(prep$N)
      for (i in seq_len(prep$N)) {
        if (prep$row_end[i] > prep$row_start[i]) {
          idx <- seq.int(prep$row_start[i] + 1L, prep$row_end[i])
          ri <- prep$Y_long[idx, m] - as.numeric(prep$X_long[idx, , drop = FALSE] %*% b_m)
          ri <- ri[!is.na(ri)]
          if (length(ri) > 0L) sb_m[i] <- mean(ri)
        }
      }
      g0 <- if (var(subj_b0) > 1e-8) stats::cov(sb_m, subj_b0) / var(subj_b0) else 0.5
      g0 <- max(-3.0, min(3.0, g0))
      theta <- c(theta, g0, g0 * 0.5)
    }
  }
  s0 <- max(0.2, stats::sd(subj_b0) * 0.8)
  s1 <- max(0.1, s0 * 0.35 / max(1.0, stats::sd(prep$t_long)))
  theta <- c(theta, log(s0), 0.0, log(s1))

  tot_py <- sum(prep$T_surv)
  for (k in seq_len(prep$K_risk)) {
    n_ev_k <- sum(prep$status == k)
    base_rate <- max(1e-4, (n_ev_k + 0.5) / max(1.0, tot_py))
    theta <- c(theta, rep(log(base_rate), prep$J_int))
    if (prep$P_surv > 0L) theta <- c(theta, rep(0.0, prep$P_surv))
    theta <- c(theta, 0.0) # alpha_val
    if (slope_assoc) theta <- c(theta, 0.0) # alpha_slope
  }
  as.numeric(theta)
}

.joint_param_names <- function(prep, slope_assoc = FALSE) {
  nm <- character(0)
  for (m in seq_len(prep$M)) {
    bm <- prep$biomarkers[m]
    nm <- c(nm, paste0("long:", bm, ":", prep$long_col_names),
            paste0("log_sigma:", bm))
    if (m >= 2L) nm <- c(nm, paste0("gamma0:", bm), paste0("gamma1:", bm))
  }
  nm <- c(nm, "ranef:log_L00", "ranef:L10", "ranef:log_L11")
  for (k in seq_len(prep$K_risk)) {
    rk <- paste0("risk", k)
    nm <- c(nm, paste0("log_h0:", rk, ":int", seq_len(prep$J_int)))
    if (prep$P_surv > 0L) nm <- c(nm, paste0("surv:", rk, ":", prep$surv_col_names))
    nm <- c(nm, paste0("alpha_val:", rk))
    if (slope_assoc) nm <- c(nm, paste0("alpha_slope:", rk))
  }
  nm
}

.unpack_joint_theta <- function(theta, prep, slope_assoc = FALSE) {
  idx <- 1L
  long_list <- vector("list", prep$M)
  names(long_list) <- prep$biomarkers
  for (m in seq_len(prep$M)) {
    beta <- theta[idx:(idx + prep$P_long - 1L)]
    names(beta) <- prep$long_col_names
    idx <- idx + prep$P_long
    sig <- unname(exp(theta[idx])); idx <- idx + 1L
    if (m >= 2L) {
      g0 <- unname(theta[idx]); g1 <- unname(theta[idx + 1L]); idx <- idx + 2L
    } else {
      g0 <- 1.0; g1 <- 1.0
    }
    long_list[[m]] <- list(beta = beta, sigma = sig, gamma0 = g0, gamma1 = g1)
  }
  L00 <- exp(theta[idx]); L10 <- theta[idx + 1L]; L11 <- exp(theta[idx + 2L])
  idx <- idx + 3L
  L <- matrix(c(L00, L10, 0.0, L11), 2L, 2L)
  D_ranef <- L %*% t(L)
  dimnames(D_ranef) <- list(c("b0", "b1"), c("b0", "b1"))

  surv_list <- vector("list", prep$K_risk)
  names(surv_list) <- paste0("risk", seq_len(prep$K_risk))
  for (k in seq_len(prep$K_risk)) {
    lh0 <- theta[idx:(idx + prep$J_int - 1L)]; idx <- idx + prep$J_int
    if (prep$P_surv > 0L) {
      phi <- theta[idx:(idx + prep$P_surv - 1L)]
      names(phi) <- prep$surv_col_names
      idx <- idx + prep$P_surv
    } else {
      phi <- numeric(0)
    }
    av <- unname(theta[idx]); idx <- idx + 1L
    aslp <- if (slope_assoc) { v <- unname(theta[idx]); idx <- idx + 1L; v } else NA_real_
    surv_list[[k]] <- list(log_h0 = unname(lh0), h0 = unname(exp(lh0)), phi = phi,
                           alpha_val = av, alpha_slope = aslp)
  }
  list(longitudinal = long_list, D_ranef = D_ranef, survival = surv_list)
}

.update_reml_h0 <- function(theta, H_obs, prep, slope_assoc, lam_cur) {
  # Fellner-Schall REML update on 1st-difference roughness of log_h0 across risks
  J <- prep$J_int
  D1 <- diff(diag(J))
  S_pen <- crossprod(D1) # J x J, rank J - 1
  V_obs <- .safe_spd_inv(H_obs)
  nm <- .joint_param_names(prep, slope_assoc = slope_assoc)
  quad_sum <- 0.0
  edf_sum <- 0.0
  for (k in seq_len(prep$K_risk)) {
    idx <- grep(paste0("^log_h0:risk", k, ":"), nm)
    h <- theta[idx]
    Vh <- V_obs[idx, idx, drop = FALSE]
    quad_sum <- quad_sum + as.numeric(t(h) %*% S_pen %*% h)
    # edf of penalized block: rank(S) - lam * tr(V * S)
    tr_vs <- sum(Vh * S_pen)
    edf_sum <- edf_sum + max(0.25, (J - 1) - lam_cur * tr_vs)
  }
  lam_new <- edf_sum / max(1e-4, quad_sum)
  max(0.05, min(50.0, lam_new))
}

.safe_spd_inv <- function(H) {
  H <- 0.5 * (H + t(H))
  eig <- eigen(H, symmetric = TRUE)
  vals <- pmax(eig$values, 1e-6)
  eig$vectors %*% (t(eig$vectors) / vals)
}
