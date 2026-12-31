# Evaluate landmark time-dependent AUROC and Brier score on held-out patients
# and benchmark dynamic biomarker predictions against a baseline-only Cox model
sim <- sim_joint_surv(
  N = 200L, M = 1L, K_risk = 1L, alpha_val = 0.95, phi = -0.50, seed = 84L
)
sp <- split_surv_data(sim$long_data, sim$surv_data, prop_train = 0.6, seed = 84L)

fit <- joint_surv(
  long_data = sp$train$long, surv_data = sp$train$surv,
  biomarkers = "y1", long_covariates = "trt", surv_covariates = "trt",
  n_intervals = 4L, ncores = 1L
)

# Compute dynamic AUROC & Brier score across two clinical landmark windows
windows <- data.frame(t_land = c(1.5, 2.5), t_hor = c(4.0, 5.5))
metrics <- do.call(rbind, lapply(seq_len(nrow(windows)), function(w) {
  tl <- windows$t_land[w]; th <- windows$t_hor[w]
  dp <- dynamic_predict(fit, sp$val$long, sp$val$surv,
                        t_land = tl, t_hor = th, ncores = 1L)
  ta <- time_auc(dp$risk_prob, sp$val$surv$T_surv, sp$val$surv$status,
                 t_land = tl, t_hor = th)
  data.frame(t_land = tl, t_hor = th, auc = round(ta$auc, 3),
             brier = round(ta$brier, 3), cases = ta$n_cases,
             controls = ta$n_controls)
}))
metrics

# Optional comparison with a baseline-only Cox proportional-hazards model
if (requireNamespace("survival", quietly = TRUE)) {
  cox_fit <- survival::coxph(survival::Surv(T_surv, status > 0) ~ trt,
                             data = sp$train$surv)
  lp_val <- stats::predict(cox_fit, newdata = sp$val$surv, type = "risk")
  ta_cox <- time_auc(lp_val, sp$val$surv$T_surv, sp$val$surv$status,
                     t_land = 1.5, t_hor = 4.0)
  cat(sprintf("Baseline Cox AUROC (1.5 -> 4.0): %.3f vs. Joint Model: %.3f\n",
              ta_cox$auc, metrics$auc[1]))
}
