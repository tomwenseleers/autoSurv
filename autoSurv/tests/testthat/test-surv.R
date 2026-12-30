test_that("exact analytical Fisher-identity gradient matches finite differences", {
  sim <- sim_joint_surv(N = 40L, M = 2L, K_risk = 2L, alpha_val = c(0.6, -0.4),
                        phi = c(-0.3, 0.2), seed = 11L)
  prep <- autoSurv:::.prep_surv_data(
    sim$long_data, sim$surv_data,
    id = "id", time = "time", biomarkers = c("y1", "y2"),
    time_surv = "T_surv", status = "status",
    long_covariates = "trt", surv_covariates = "trt",
    n_intervals = 3L
  )
  th <- autoSurv:::.init_joint_theta(prep, slope_assoc = TRUE, fix_alpha = FALSE)
  # Perturb away from 0 to test non-zero alpha and gamma derivatives
  th <- th + seq(-0.15, 0.15, length.out = length(th))

  for (atype in c(0L, 1L)) {
    ev0 <- autoSurv:::surv_joint_eval_cpp(
      theta = th, N = prep$N, M = prep$M, P_long = prep$P_long,
      K_risk = prep$K_risk, J_int = prep$J_int, P_surv = prep$P_surv,
      use_slope_assoc = TRUE, assoc_type = atype,
      row_start = prep$row_start, row_end = prep$row_end,
      t_long = prep$t_long, X_long = prep$X_long, Y_long = prep$Y_long,
      X_long_base = prep$X_long_base,
      T_surv = prep$T_surv, status = prep$status, W_surv = prep$W_surv,
      knots = prep$knots, lam_h0_smooth = 0.5, lam_ridge = 1e-3,
      fix_alpha = FALSE, ncores = 1L
    )
    eps <- 1e-5
    g_fd <- numeric(length(th))
    for (d in seq_along(th)) {
      tp <- th; tm <- th
      tp[d] <- tp[d] + eps; tm[d] <- tm[d] - eps
      fp <- autoSurv:::surv_joint_eval_cpp(
        theta = tp, N = prep$N, M = prep$M, P_long = prep$P_long,
        K_risk = prep$K_risk, J_int = prep$J_int, P_surv = prep$P_surv,
        use_slope_assoc = TRUE, assoc_type = atype,
        row_start = prep$row_start, row_end = prep$row_end,
        t_long = prep$t_long, X_long = prep$X_long, Y_long = prep$Y_long,
        X_long_base = prep$X_long_base,
        T_surv = prep$T_surv, status = prep$status, W_surv = prep$W_surv,
        knots = prep$knots, lam_h0_smooth = 0.5, lam_ridge = 1e-3,
        fix_alpha = FALSE, ncores = 1L
      )$pen_neg_loglik
      fm <- autoSurv:::surv_joint_eval_cpp(
        theta = tm, N = prep$N, M = prep$M, P_long = prep$P_long,
        K_risk = prep$K_risk, J_int = prep$J_int, P_surv = prep$P_surv,
        use_slope_assoc = TRUE, assoc_type = atype,
        row_start = prep$row_start, row_end = prep$row_end,
        t_long = prep$t_long, X_long = prep$X_long, Y_long = prep$Y_long,
        X_long_base = prep$X_long_base,
        T_surv = prep$T_surv, status = prep$status, W_surv = prep$W_surv,
        knots = prep$knots, lam_h0_smooth = 0.5, lam_ridge = 1e-3,
        fix_alpha = FALSE, ncores = 1L
      )$pen_neg_loglik
      g_fd[d] <- (fp - fm) / (2 * eps)
    }
    max_rel <- max(abs(ev0$grad - g_fd) / pmax(1.0, abs(g_fd)))
    expect_lt(max_rel, 1e-5)
  }
})

test_that("single-biomarker joint_surv converges, recovers alpha & predicts dynamically", {
  sim <- sim_joint_surv(N = 250L, M = 1L, K_risk = 1L, alpha_val = 0.9, phi = -0.6, seed = 21L)
  fit <- joint_surv(
    sim$long_data, sim$surv_data,
    biomarkers = "y1", long_covariates = "trt", surv_covariates = "trt",
    n_intervals = 4L, ncores = 2L
  )
  expect_s3_class(fit, "autoSurv")
  expect_true(fit$converged)
  expect_equal(fit$survival$risk1$alpha_val, 0.9, tolerance = 0.25)
  expect_equal(unname(fit$survival$risk1$phi["trt"]), -0.6, tolerance = 0.35)

  ci <- confint(fit)
  expect_true(all(c("term", "estimate", "se", "lower", "upper", "p_value") %in% names(ci)))
  expect_true(all(ci$se > 0))

  dp <- dynamic_predict(fit, sim$long_data, sim$surv_data, t_land = 2.0, t_hor = 5.0)
  expect_equal(nrow(dp), 250L)
  expect_true(all(dp$surv_prob >= 0 & dp$surv_prob <= 1))
  ta <- time_auc(dp$risk_prob, sim$surv_data$T_surv, sim$surv_data$status, t_land = 2.0, t_hor = 5.0)
  expect_gt(ta$auc, 0.70)
})

test_that("multi-biomarker competing-risks joint_surv handles missing values and validates", {
  sim <- sim_joint_surv(N = 300L, M = 3L, K_risk = 2L, alpha_val = c(0.9, -0.6),
                        phi = c(-0.4, 0.3), missing_prob = 0.15, seed = 31L)
  sp <- split_surv_data(sim$long_data, sim$surv_data, prop_train = 0.5, seed = 32L)
  expect_equal(length(intersect(sp$train_ids, sp$val_ids)), 0L)

  fit_tr <- joint_surv(
    sp$train$long, sp$train$surv,
    biomarkers = c("y1", "y2", "y3"),
    long_covariates = "trt", surv_covariates = "trt",
    n_intervals = 4L, ncores = 2L
  )
  expect_true(fit_tr$converged)
  expect_gt(fit_tr$survival$risk1$alpha_val, 0.3)
  expect_lt(fit_tr$survival$risk2$alpha_val, -0.1)

  v_ui <- validate_surv(fit_tr, sp$val$long, sp$val$surv, null_mode = "val_refit")
  expect_true(v_ui$confirmed)
  expect_gt(v_ui$log_e, log(20))

  v_pr <- validate_surv(fit_tr, sp$val$long, sp$val$surv,
                        train_long = sp$train$long, train_surv = sp$train$surv,
                        null_mode = "train_refit")
  expect_true(v_pr$confirmed)
  expect_lt(v_pr$p_value, 0.01)
})

test_that("patient-disjoint null validation does not over-reject when alpha = 0", {
  sim0 <- sim_joint_surv(N = 200L, M = 1L, K_risk = 1L, alpha_val = 0.0, phi = -0.3, seed = 41L)
  sp <- split_surv_data(sim0$long_data, sim0$surv_data, prop_train = 0.5, seed = 42L)
  fit0 <- joint_surv(sp$train$long, sp$train$surv, biomarkers = "y1",
                     long_covariates = "trt", surv_covariates = "trt", n_intervals = 4L)
  v0 <- validate_surv(fit0, sp$val$long, sp$val$surv, null_mode = "val_refit")
  expect_false(v0$confirmed)
})
