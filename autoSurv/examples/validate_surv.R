# Patient-disjoint validation of biomarker-survival association (H0: alpha = 0)
# 1. True biomarker-hazard link (alpha = 0.90)
sim_sig <- sim_joint_surv(
  N = 180L, M = 1L, K_risk = 1L, alpha_val = 0.90, phi = -0.45, seed = 111L
)
sp_sig <- split_surv_data(sim_sig$long_data, sim_sig$surv_data,
                          prop_train = 0.5, seed = 112L)
fit_sig <- joint_surv(
  sp_sig$train$long, sp_sig$train$surv,
  biomarkers = "y1", long_covariates = "trt", surv_covariates = "trt",
  n_intervals = 4L, ncores = 1L
)

# Exact Universal Inference e-value (val_refit) & paired patient test (train_refit)
v_ui <- validate_surv(
  fit_sig, val_long = sp_sig$val$long, val_surv = sp_sig$val$surv,
  null_mode = "val_refit", ncores = 1L
)
v_paired <- validate_surv(
  fit_sig, val_long = sp_sig$val$long, val_surv = sp_sig$val$surv,
  train_long = sp_sig$train$long, train_surv = sp_sig$train$surv,
  null_mode = "train_refit", ncores = 1L
)
cat(sprintf("True alpha = 0.90 -> UI log_e = %.2f (confirmed = %s) | paired p = %.4g\n",
            v_ui$log_e, v_ui$confirmed, v_paired$p_value))

# 2. Null biomarker control (alpha = 0.0 -> UI controls Type-I error)
sim_null <- sim_joint_surv(
  N = 160L, M = 1L, K_risk = 1L, alpha_val = 0.0, phi = -0.35, seed = 113L
)
sp_null <- split_surv_data(sim_null$long_data, sim_null$surv_data,
                           prop_train = 0.5, seed = 114L)
fit_null <- joint_surv(
  sp_null$train$long, sp_null$train$surv,
  biomarkers = "y1", long_covariates = "trt", surv_covariates = "trt",
  n_intervals = 4L, ncores = 1L
)
v_null <- validate_surv(
  fit_null, val_long = sp_null$val$long, val_surv = sp_null$val$surv,
  null_mode = "val_refit", ncores = 1L
)
cat(sprintf("Null alpha = 0.00 -> UI log_e = %.2f (confirmed = %s)\n",
            v_null$log_e, v_null$confirmed))
