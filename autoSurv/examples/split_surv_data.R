# Stratified patient-disjoint split for a competing-risks clinical trial cohort
sim <- sim_joint_surv(
  N = 160L, M = 2L, K_risk = 2L,
  alpha_val = c(0.85, -0.50), phi = c(-0.40, 0.25), seed = 95L
)

sp <- split_surv_data(
  long_data = sim$long_data, surv_data = sim$surv_data,
  id = "id", status = "status", prop_train = 0.6, seed = 95L
)

# Verify zero patient overlap in both survival and longitudinal tables
cat("Patient overlap (surv):", length(intersect(sp$train_ids, sp$val_ids)),
    "| (long):", length(intersect(sp$train$long$id, sp$val$long$id)), "\n")

# Confirm competing-risk event proportions are stratified across splits
rbind(
  train = round(prop.table(table(sp$train$surv$status)), 3),
  val   = round(prop.table(table(sp$val$surv$status)), 3)
)
