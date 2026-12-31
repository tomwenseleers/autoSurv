# Simulate a 2-biomarker, 2-competing-risks clinical trial cohort with
# informative dropout and 12% intermittent lab missingness
sim <- sim_joint_surv(
  N = 150L, M = 2L, K_risk = 2L,
  alpha_val = c(0.90, -0.50), phi = c(-0.50, 0.20),
  missing_prob = 0.12, seed = 14L
)

# Event distribution (0 = right-censored, 1 = progression, 2 = competing risk)
table(status = sim$surv_data$status)

# Verify informative dropout: patients with earlier events have fewer follow-up visits
visits_per_id <- as.integer(table(factor(sim$long_data$id, levels = sim$surv_data$id)))
cat(sprintf("Mean visits: censored = %.1f vs. event = %.1f | NA rate y2 = %.1f%%\n",
            mean(visits_per_id[sim$surv_data$status == 0L]),
            mean(visits_per_id[sim$surv_data$status > 0L]),
            100 * mean(is.na(sim$long_data$y2))))
head(sim$long_data, 5)
