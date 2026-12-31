# 1. Single-biomarker oncology/hepatology trial: serial log-biomarker (e.g., log-PSA
#    or log-bilirubin) jointly modelled with time-to-progression under REML hazard smoothing
sim1 <- sim_joint_surv(
  N = 150L, M = 1L, K_risk = 1L, alpha_val = 0.85, phi = -0.55, seed = 21L
)
names(sim1$long_data)[names(sim1$long_data) == "y1"] <- "log_bili"

fit1 <- joint_surv(
  long_data = sim1$long_data, surv_data = sim1$surv_data,
  id = "id", time = "time", biomarkers = "log_bili",
  time_surv = "T_surv", status = "status",
  long_covariates = "trt", surv_covariates = "trt",
  association = "current_value", n_intervals = 4L, lam_h0 = "reml", ncores = 1L
)
summary(fit1)
round(fit1$D_ranef, 3)

# 2. Multi-biomarker competing-risks joint model with intermittent lab missingness
#    (Risk 1: disease progression; Risk 2: competing transplant / non-cancer mortality)
sim2 <- sim_joint_surv(
  N = 160L, M = 2L, K_risk = 2L, alpha_val = c(0.85, -0.55),
  phi = c(-0.45, 0.25), missing_prob = 0.10, seed = 31L
)
fit2 <- joint_surv(
  long_data = sim2$long_data, surv_data = sim2$surv_data,
  biomarkers = c("y1", "y2"),
  long_covariates = "trt", surv_covariates = "trt",
  n_intervals = 4L, ncores = 1L
)
fit2
