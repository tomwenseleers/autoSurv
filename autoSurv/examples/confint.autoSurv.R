# Compare subject-clustered Huber-White sandwich vs. exact observed Hessian
# 95% CIs for a clinical joint longitudinal-survival model
sim <- sim_joint_surv(
  N = 160L, M = 1L, K_risk = 1L, alpha_val = 0.85, phi = -0.55, seed = 52L
)
fit <- joint_surv(
  long_data = sim$long_data, surv_data = sim$surv_data,
  biomarkers = "y1", long_covariates = "trt",
  surv_covariates = c("trt", "x_cont"),
  n_intervals = 4L, ncores = 1L
)

# 1. Subset survival hazard ratios & biomarker association via regex patterns
ci_sand <- confint(fit, parm = c("^surv:", "^alpha_"), se_type = "sandwich")
ci_obs  <- confint(fit, parm = c("^surv:", "^alpha_"), se_type = "observed")

data.frame(
  term = ci_sand$term,
  log_HR = round(ci_sand$estimate, 3),
  HR = round(exp(ci_sand$estimate), 3),
  se_sand = round(ci_sand$se, 3),
  se_obs = round(ci_obs$se, 3),
  ci95_lo = round(ci_sand$lower, 3),
  ci95_hi = round(ci_sand$upper, 3)
)

# 2. Longitudinal biomarker trajectory fixed-effect CIs
confint(fit, parm = "^long:", level = 0.95)
