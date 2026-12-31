# Personalized landmark dynamic survival prediction for held-out oncology patients
sim <- sim_joint_surv(
  N = 180L, M = 1L, K_risk = 1L, alpha_val = 0.90, phi = -0.55, seed = 73L
)
sp <- split_surv_data(sim$long_data, sim$surv_data, prop_train = 0.65, seed = 73L)

fit <- joint_surv(
  long_data = sp$train$long, surv_data = sp$train$surv,
  biomarkers = "y1", long_covariates = "trt", surv_covariates = "trt",
  n_intervals = 4L, ncores = 1L
)

# Predict 3-year conditional survival P(T > 5 | T > 2, Y(t <= 2)) on held-out patients
at_risk <- sp$val$surv$T_surv > 2.0
val_surv_l <- sp$val$surv[at_risk, , drop = FALSE]
val_long_l <- sp$val$long[sp$val$long$id %in% val_surv_l$id, , drop = FALSE]

dp <- dynamic_predict(
  fit, long_data = val_long_l, surv_data = val_surv_l,
  t_land = 2.0, t_hor = 5.0, ncores = 1L
)
head(dp, 6)

# Compare dynamic survival curves over horizons t = 3..6 for highest vs. lowest risk patient
hi_id <- dp$id[which.max(dp$risk_prob)]
lo_id <- dp$id[which.min(dp$risk_prob)]
horizons <- c(3.0, 4.0, 5.0, 6.0)
curve_df <- do.call(rbind, lapply(horizons, function(h) {
  p <- dynamic_predict(fit,
                       long_data = val_long_l[val_long_l$id %in% c(hi_id, lo_id), ],
                       surv_data = val_surv_l[val_surv_l$id %in% c(hi_id, lo_id), ],
                       t_land = 2.0, t_hor = h, ncores = 1L)
  p$group <- ifelse(p$id == hi_id, "high_risk", "low_risk")
  p[, c("group", "t_hor", "surv_prob", "risk_prob")]
}))
curve_df
