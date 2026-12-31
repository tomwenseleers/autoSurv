# Publication-ready diagnostic plots for a competing-risks clinical joint model
sim <- sim_joint_surv(
  N = 140L, M = 1L, K_risk = 2L,
  alpha_val = c(0.85, -0.55), phi = c(-0.50, 0.25), seed = 121L
)
fit <- joint_surv(
  long_data = sim$long_data, surv_data = sim$surv_data,
  biomarkers = "y1",
  long_covariates = "trt", surv_covariates = c("trt", "x_cont"),
  n_intervals = 4L, ncores = 1L
)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  # 1. Forest plot of survival & biomarker association log-hazard ratios (95% sandwich CIs)
  p_forest <- plot(fit, type = "forest", se_type = "sandwich")
  print(p_forest)

  # 2. Piecewise-exponential baseline hazard step curves across competing risks
  p_haz <- plot(fit, type = "hazard")
  print(p_haz)
}
