#' Simulate Multivariate Joint Longitudinal-Survival & Competing-Risks Data
#'
#' Generates realistic clinical cohorts with \eqn{M \ge 1} correlated
#' longitudinal biomarkers, informative dropout driven by exact inverse-CDF
#' event times under the true shared-trajectory hazard, competing risks, and
#' administrative right-censoring.
#'
#' @param N Number of subjects (default `400L`).
#' @param M Number of correlated longitudinal biomarkers (default `1L`).
#' @param K_risk Number of competing event types (default `1L`).
#' @param alpha_val Numeric vector of length `K_risk` giving true current-value
#'   association parameters (default `0.8` for `K_risk = 1`).
#' @param phi Numeric vector of length `K_risk` giving true treatment/covariate
#'   log-hazard ratios (default `-0.5`).
#' @param beta_long Optional \eqn{3 \times M} matrix of longitudinal fixed effects
#'   (rows: intercept, time slope, binary covariate `trt`).
#' @param sigma_long Residual measurement-error SD per biomarker (default `0.5`).
#' @param D_ranef \eqn{2 \times 2} covariance matrix of subject random intercept
#'   and slope `(b0, b1)`.
#' @param gamma0 Loading vector of length `M` on `b0` (`gamma0[1] = 1`).
#' @param gamma1 Loading vector of length `M` on `b1 * t` (`gamma1[1] = 1`).
#' @param h0_base Baseline hazard level per risk (default `0.08`).
#' @param max_time Administrative follow-up horizon (default `8.0`).
#' @param visit_times Numeric vector of scheduled longitudinal visit times.
#' @param missing_prob Entry-level biomarker missingness probability (default `0`).
#' @param seed Optional integer random seed.
#'
#' @return A list with `long_data`, `surv_data`, `truth`, and `b_true`.
#' @example examples/sim_joint_surv.R
#' @export
sim_joint_surv <- function(N = 400L, M = 1L, K_risk = 1L,
                           alpha_val = NULL, phi = NULL,
                           beta_long = NULL, sigma_long = NULL,
                           D_ranef = matrix(c(0.8, 0.12, 0.12, 0.16), 2L, 2L),
                           gamma0 = NULL, gamma1 = NULL,
                           h0_base = NULL, max_time = 8.0,
                           visit_times = seq(0, 7.5, by = 0.75),
                           missing_prob = 0.0,
                           seed = 42L) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(alpha_val)) alpha_val <- if (K_risk == 1L) 0.8 else c(0.8, -0.5, rep(0.3, max(0L, K_risk - 2L)))[seq_len(K_risk)]
  if (is.null(phi)) phi <- rep(-0.5, K_risk)
  if (is.null(h0_base)) h0_base <- rep(0.08 / K_risk, K_risk)
  if (is.null(sigma_long)) sigma_long <- rep(0.5, M)
  if (is.null(gamma0)) gamma0 <- if (M == 1L) 1.0 else c(1.0, seq(0.8, -0.7, length.out = M - 1L))
  if (is.null(gamma1)) gamma1 <- if (M == 1L) 1.0 else c(1.0, seq(0.7, -0.6, length.out = M - 1L))
  if (is.null(beta_long)) {
    beta_long <- matrix(0.0, 3L, M)
    beta_long[1L, ] <- seq(0.5, 1.5, length.out = M)
    beta_long[2L, ] <- seq(0.25, -0.15, length.out = M)
    beta_long[3L, ] <- seq(-0.4, 0.3, length.out = M)
  }

  L <- t(chol(D_ranef))
  Z <- matrix(stats::rnorm(2L * N), 2L, N)
  B <- t(L %*% Z) # N x 2
  trt <- stats::rbinom(N, 1L, 0.5) - 0.5
  x_cont <- stats::rnorm(N)

  # Exact inverse-CDF event time for hazard h_k(t) = h0_k * exp(c0 + c1 * t)
  # Cumulative hazard H_k(t) = h0_k * exp(c0) * (exp(c1 * t) - 1) / c1 = E ~ Exp(1)
  T_ev <- rep(Inf, N)
  ev_type <- integer(N)
  for (k in seq_len(K_risk)) {
    E_k <- stats::rexp(N)
    c0 <- phi[k] * trt + alpha_val[k] * (beta_long[1L, 1L] + beta_long[3L, 1L] * trt + B[, 1L])
    c1 <- alpha_val[k] * (beta_long[2L, 1L] + B[, 2L])
    rate0 <- h0_base[k] * exp(pmax(-25, pmin(20, c0)))
    t_k <- ifelse(
      abs(c1) < 1e-6,
      E_k / rate0,
      {
        arg <- 1.0 + c1 * E_k / rate0
        ifelse(arg > 0, log(pmax(1e-12, arg)) / c1, Inf)
      }
    )
    t_k[t_k < 0] <- Inf
    upd <- t_k < T_ev
    T_ev[upd] <- t_k[upd]
    ev_type[upd] <- k
  }
  C_time <- stats::runif(N, 0.4 * max_time, max_time)
  T_obs <- pmin(T_ev, C_time, max_time)
  status <- ifelse(T_ev <= pmin(C_time, max_time), ev_type, 0L)
  T_obs <- pmax(T_obs, 0.05)

  surv_data <- data.frame(
    id = seq_len(N),
    T_surv = T_obs,
    status = as.integer(status),
    trt = trt,
    x_cont = x_cont
  )

  # Longitudinal visits strictly prior to event/censoring (informative dropout!)
  long_rows <- vector("list", N)
  for (i in seq_len(N)) {
    vt <- visit_times[visit_times < T_obs[i]]
    if (length(vt) == 0L) vt <- 0.0
    n_i <- length(vt)
    Y_i <- matrix(NA_real_, n_i, M)
    for (m in seq_len(M)) {
      mu <- beta_long[1L, m] + beta_long[2L, m] * vt + beta_long[3L, m] * trt[i] +
        gamma0[m] * B[i, 1L] + gamma1[m] * B[i, 2L] * vt
      y_m <- mu + stats::rnorm(n_i, 0, sigma_long[m])
      if (missing_prob > 0 && n_i > 1L) {
        na_mask <- stats::runif(n_i) < missing_prob
        if (all(na_mask)) na_mask[1L] <- FALSE
        y_m[na_mask] <- NA_real_
      }
      Y_i[, m] <- y_m
    }
    df_i <- data.frame(id = i, time = vt, trt = trt[i])
    for (m in seq_len(M)) df_i[[paste0("y", m)]] <- Y_i[, m]
    long_rows[[i]] <- df_i
  }
  long_data <- do.call(rbind, long_rows)
  rownames(long_data) <- NULL

  list(
    long_data = long_data,
    surv_data = surv_data,
    b_true = B,
    truth = list(
      alpha_val = alpha_val, phi = phi, beta_long = beta_long,
      sigma_long = sigma_long, D_ranef = D_ranef,
      gamma0 = gamma0, gamma1 = gamma1, h0_base = h0_base
    )
  )
}
