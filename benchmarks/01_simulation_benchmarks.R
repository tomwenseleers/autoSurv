suppressPackageStartupMessages({
  library(autoSurv)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoSurv/benchmarks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== autoSurv Benchmark 1: Adversarial Simulation & Coverage ===\n")

# Helper: naive time-varying LOCF Cox model on counting-process (start, stop, ev)
fit_naive_tvc_cox <- function(long_data, surv_data) {
  # Construct counting-process intervals per patient using last observed y1
  rows <- vector("list", nrow(surv_data))
  for (i in seq_len(nrow(surv_data))) {
    sid <- surv_data$id[i]
    Ti <- surv_data$T_surv[i]
    ev <- as.integer(surv_data$status[i] == 1L)
    trti <- surv_data$trt[i]
    sub <- long_data[long_data$id == sid & long_data$time < Ti, , drop = FALSE]
    if (nrow(sub) == 0L) next
    sub <- sub[order(sub$time), , drop = FALSE]
    tstart <- sub$time
    tstop <- c(sub$time[-1L], Ti)
    ok <- tstop > tstart
    tstart <- tstart[ok]; tstop <- tstop[ok]; y1 <- sub$y1[ok]
    if (length(tstart) == 0L) next
    ev_vec <- integer(length(tstart))
    ev_vec[length(ev_vec)] <- ev
    rows[[i]] <- data.frame(id = sid, tstart = tstart, tstop = tstop,
                            ev = ev_vec, trt = trti, y1 = y1)
  }
  cp <- do.call(rbind, rows)
  fit <- survival::coxph(survival::Surv(tstart, tstop, ev) ~ trt + y1, data = cp)
  sm <- summary(fit)$coefficients
  list(
    alpha = unname(sm["y1", "coef"]),
    alpha_se = unname(sm["y1", "se(coef)"]),
    phi = unname(sm["trt", "coef"]),
    phi_se = unname(sm["trt", "se(coef)"])
  )
}

# ---------------------------------------------------------------------------
# Scenario A: Informative Dropout & Measurement Error (M=1, K=1, 25 reps)
# ---------------------------------------------------------------------------
cat("\n--- Scenario A: Informative Dropout (N=400, sigma=0.6, 25 reps) ---\n")
n_rep_A <- 25L
alpha_true <- 0.90
phi_true <- -0.50

res_A <- vector("list", n_rep_A)
for (r in seq_len(n_rep_A)) {
  sim <- sim_joint_surv(
    N = 400L, M = 1L, K_risk = 1L,
    alpha_val = alpha_true, phi = phi_true,
    sigma_long = 0.65,
    D_ranef = matrix(c(0.7, 0.10, 0.10, 0.15), 2L, 2L),
    h0_base = 0.06, max_time = 8.0,
    visit_times = seq(0, 7.5, by = 1.0),
    seed = 1000L + r
  )
  t1 <- proc.time()[["elapsed"]]
  fit <- joint_surv(
    sim$long_data, sim$surv_data,
    biomarkers = "y1", long_covariates = "trt", surv_covariates = "trt",
    n_intervals = 5L, ncores = 4L
  )
  t_jm <- proc.time()[["elapsed"]] - t1
  ci_s <- confint(fit, se_type = "sandwich")
  ci_o <- confint(fit, se_type = "observed")
  ia <- match("alpha_val:risk1", ci_s$term)
  ip <- match("surv:risk1:trt", ci_s$term)

  t2 <- proc.time()[["elapsed"]]
  cox <- fit_naive_tvc_cox(sim$long_data, sim$surv_data)
  t_cox <- proc.time()[["elapsed"]] - t2

  # Out-of-sample dynamic AUC on fresh test cohort of 300 patients
  sim_te <- sim_joint_surv(
    N = 300L, M = 1L, K_risk = 1L,
    alpha_val = alpha_true, phi = phi_true,
    sigma_long = 0.65,
    D_ranef = matrix(c(0.7, 0.10, 0.10, 0.15), 2L, 2L),
    h0_base = 0.06, max_time = 8.0,
    visit_times = seq(0, 7.5, by = 1.0),
    seed = 5000L + r
  )
  dp <- dynamic_predict(fit, sim_te$long_data, sim_te$surv_data, t_land = 2.0, t_hor = 5.0, ncores = 4L)
  ta_jm <- time_auc(dp$risk_prob, sim_te$surv_data$T_surv, sim_te$surv_data$status, 2.0, 5.0)
  # Naive LOCF linear predictor at t_land = 2.0
  locf_y <- vapply(sim_te$surv_data$id, function(sid) {
    sub <- sim_te$long_data[sim_te$long_data$id == sid & sim_te$long_data$time <= 2.0, ]
    if (nrow(sub) == 0L) NA_real_ else sub$y1[nrow(sub)]
  }, numeric(1))
  lp_cox <- cox$phi * sim_te$surv_data$trt + cox$alpha * locf_y
  rk_cox <- 1 / (1 + exp(-lp_cox))
  ta_cox <- time_auc(rk_cox, sim_te$surv_data$T_surv, sim_te$surv_data$status, 2.0, 5.0)

  res_A[[r]] <- data.frame(
    rep = r, converged = fit$converged, time_jm = t_jm, time_cox = t_cox,
    jm_alpha = ci_s$estimate[ia], jm_alpha_se_s = ci_s$se[ia], jm_alpha_se_o = ci_o$se[ia],
    jm_alpha_cov_s = (ci_s$lower[ia] <= alpha_true & alpha_true <= ci_s$upper[ia]),
    jm_alpha_cov_o = (ci_o$lower[ia] <= alpha_true & alpha_true <= ci_o$upper[ia]),
    jm_phi = ci_s$estimate[ip],
    jm_phi_cov_s = (ci_s$lower[ip] <= phi_true & phi_true <= ci_s$upper[ip]),
    jm_phi_cov_o = (ci_o$lower[ip] <= phi_true & phi_true <= ci_o$upper[ip]),
    cox_alpha = cox$alpha,
    cox_alpha_cov = (cox$alpha - 1.96 * cox$alpha_se <= alpha_true & alpha_true <= cox$alpha + 1.96 * cox$alpha_se),
    cox_phi = cox$phi,
    cox_phi_cov = (cox$phi - 1.96 * cox$phi_se <= phi_true & phi_true <= cox$phi + 1.96 * cox$phi_se),
    auc_jm = ta_jm$auc, auc_cox = ta_cox$auc
  )
}
df_A <- do.call(rbind, res_A)
cat(sprintf("autoSurv: alpha=%.3f (true %.2f, RMSE=%.3f), cov_sand=%.1f%%, cov_obs=%.1f%% | phi=%.3f (cov=%.1f%%) | AUC=%.3f | time=%.2fs\n",
            mean(df_A$jm_alpha), alpha_true, sqrt(mean((df_A$jm_alpha - alpha_true)^2)),
            100 * mean(df_A$jm_alpha_cov_s), 100 * mean(df_A$jm_alpha_cov_o),
            mean(df_A$jm_phi), 100 * mean(df_A$jm_phi_cov_s), mean(df_A$auc_jm), mean(df_A$time_jm)))
cat(sprintf("Naive TVC Cox: alpha=%.3f (RMSE=%.3f), cov=%.1f%% | phi=%.3f (cov=%.1f%%) | AUC=%.3f\n",
            mean(df_A$cox_alpha), sqrt(mean((df_A$cox_alpha - alpha_true)^2)),
            100 * mean(df_A$cox_alpha_cov), mean(df_A$cox_phi), 100 * mean(df_A$cox_phi_cov),
            mean(df_A$auc_cox)))

# ---------------------------------------------------------------------------
# Scenario B: Multivariate M=4 Biomarkers + Competing Risks (K=2) + 15% NA (20 reps)
# ---------------------------------------------------------------------------
cat("\n--- Scenario B: 4 Biomarkers + Competing Risks + 15% NA (N=500, 20 reps) ---\n")
n_rep_B <- 20L
a_true_B <- c(0.85, -0.55)
p_true_B <- c(-0.50, 0.30)
res_B <- vector("list", n_rep_B)
for (r in seq_len(n_rep_B)) {
  sim <- sim_joint_surv(
    N = 500L, M = 4L, K_risk = 2L,
    alpha_val = a_true_B, phi = p_true_B,
    sigma_long = rep(0.5, 4L), missing_prob = 0.15,
    h0_base = c(0.05, 0.04), max_time = 8.0,
    seed = 2000L + r
  )
  t1 <- proc.time()[["elapsed"]]
  fit <- joint_surv(
    sim$long_data, sim$surv_data,
    biomarkers = paste0("y", 1:4),
    long_covariates = "trt", surv_covariates = "trt",
    n_intervals = 5L, ncores = 4L
  )
  el <- proc.time()[["elapsed"]] - t1
  ci_s <- confint(fit, se_type = "sandwich")
  ci_o <- confint(fit, se_type = "observed")
  ia1 <- match("alpha_val:risk1", ci_s$term)
  ia2 <- match("alpha_val:risk2", ci_s$term)
  ip1 <- match("surv:risk1:trt", ci_s$term)
  ip2 <- match("surv:risk2:trt", ci_s$term)
  res_B[[r]] <- data.frame(
    rep = r, converged = fit$converged, time = el,
    a1 = ci_s$estimate[ia1], a2 = ci_s$estimate[ia2],
    a1_cov_s = (ci_s$lower[ia1] <= a_true_B[1] & a_true_B[1] <= ci_s$upper[ia1]),
    a2_cov_s = (ci_s$lower[ia2] <= a_true_B[2] & a_true_B[2] <= ci_s$upper[ia2]),
    a1_cov_o = (ci_o$lower[ia1] <= a_true_B[1] & a_true_B[1] <= ci_o$upper[ia1]),
    a2_cov_o = (ci_o$lower[ia2] <= a_true_B[2] & a_true_B[2] <= ci_o$upper[ia2]),
    p1_cov_s = (ci_s$lower[ip1] <= p_true_B[1] & p_true_B[1] <= ci_s$upper[ip1]),
    p2_cov_s = (ci_s$lower[ip2] <= p_true_B[2] & p_true_B[2] <= ci_s$upper[ip2])
  )
}
df_B <- do.call(rbind, res_B)
cat(sprintf("Multi-biomarker CR (M=4, K=2, 15%% NA): conv=%d/%d | a1=%.3f (cov=%.1f%%), a2=%.3f (cov=%.1f%%) | phi cov=(%.1f%%, %.1f%%) | time=%.2fs\n",
            sum(df_B$converged), n_rep_B,
            mean(df_B$a1), 100 * mean(df_B$a1_cov_s),
            mean(df_B$a2), 100 * mean(df_B$a2_cov_s),
            100 * mean(df_B$p1_cov_s), 100 * mean(df_B$p2_cov_s),
            mean(df_B$time)))

# ---------------------------------------------------------------------------
# Scenario C: 100-Replicate Patient-Disjoint Null Validation (alpha = 0) & Power
# ---------------------------------------------------------------------------
cat("\n--- Scenario C: 100-Rep Disjoint-Patient Null Validation (alpha=0) & Signal Power ---\n")
n_null <- 100L
null_ui <- logical(n_null); null_tr <- logical(n_null)
null_loge <- numeric(n_null)
for (r in seq_len(n_null)) {
  sim0 <- sim_joint_surv(N = 300L, M = 1L, K_risk = 1L, alpha_val = 0.0, phi = -0.4, seed = 3000L + r)
  sp <- split_surv_data(sim0$long_data, sim0$surv_data, prop_train = 0.5, seed = 4000L + r)
  fit_tr <- joint_surv(sp$train$long, sp$train$surv, biomarkers = "y1",
                       long_covariates = "trt", surv_covariates = "trt",
                       n_intervals = 4L, compute_hessian = FALSE, ncores = 4L)
  v_ui <- validate_surv(fit_tr, sp$val$long, sp$val$surv, null_mode = "val_refit", ncores = 4L)
  v_tr <- validate_surv(fit_tr, sp$val$long, sp$val$surv,
                        train_long = sp$train$long, train_surv = sp$train$surv,
                        null_mode = "train_refit", ncores = 4L)
  null_ui[r] <- v_ui$confirmed
  null_tr[r] <- v_tr$confirmed
  null_loge[r] <- v_ui$log_e
}

n_sig <- 30L
sig_ui <- logical(n_sig); sig_tr <- logical(n_sig)
for (r in seq_len(n_sig)) {
  sim1 <- sim_joint_surv(N = 300L, M = 1L, K_risk = 1L, alpha_val = 0.85, phi = -0.4, seed = 6000L + r)
  sp <- split_surv_data(sim1$long_data, sim1$surv_data, prop_train = 0.5, seed = 7000L + r)
  fit_tr <- joint_surv(sp$train$long, sp$train$surv, biomarkers = "y1",
                       long_covariates = "trt", surv_covariates = "trt",
                       n_intervals = 4L, compute_hessian = FALSE, ncores = 4L)
  v_ui <- validate_surv(fit_tr, sp$val$long, sp$val$surv, null_mode = "val_refit", ncores = 4L)
  v_tr <- validate_surv(fit_tr, sp$val$long, sp$val$surv,
                        train_long = sp$train$long, train_surv = sp$train$surv,
                        null_mode = "train_refit", ncores = 4L)
  sig_ui[r] <- v_ui$confirmed
  sig_tr[r] <- v_tr$confirmed
}
cat(sprintf("100-Rep Null FWER: val_refit (exact UI) = %d/100 (%.1f%%) | train_refit (paired) = %d/100 (%.1f%%)\n",
            sum(null_ui), 100 * mean(null_ui), sum(null_tr), 100 * mean(null_tr)))
cat(sprintf("30-Rep Signal Power: val_refit (exact UI) = %d/30 (%.1f%%) | train_refit (paired) = %d/30 (%.1f%%)\n",
            sum(sig_ui), 100 * mean(sig_ui), sum(sig_tr), 100 * mean(sig_tr)))

summary_tbl <- data.frame(
  Scenario = c("1-Biomarker autoSurv", "1-Biomarker Naive TVC Cox",
               "4-Biomarker Competing Risks (Risk 1)", "4-Biomarker Competing Risks (Risk 2)"),
  True_Alpha = c(alpha_true, alpha_true, a_true_B[1], a_true_B[2]),
  Est_Alpha = c(mean(df_A$jm_alpha), mean(df_A$cox_alpha), mean(df_B$a1), mean(df_B$a2)),
  RMSE_Alpha = c(sqrt(mean((df_A$jm_alpha - alpha_true)^2)),
                 sqrt(mean((df_A$cox_alpha - alpha_true)^2)),
                 sqrt(mean((df_B$a1 - a_true_B[1])^2)),
                 sqrt(mean((df_B$a2 - a_true_B[2])^2))),
  Cov95_Sand = c(100 * mean(df_A$jm_alpha_cov_s), 100 * mean(df_A$cox_alpha_cov),
                 100 * mean(df_B$a1_cov_s), 100 * mean(df_B$a2_cov_s)),
  Cov95_Obs = c(100 * mean(df_A$jm_alpha_cov_o), NA_real_,
                100 * mean(df_B$a1_cov_o), 100 * mean(df_B$a2_cov_o)),
  Mean_Time_s = c(mean(df_A$time_jm), mean(df_A$time_cox), mean(df_B$time), mean(df_B$time))
)
write.csv(summary_tbl, file.path(out_dir, "sim_benchmarks_summary.csv"), row.names = FALSE)
saveRDS(list(df_A = df_A, df_B = df_B, null_ui = null_ui, null_tr = null_tr,
             null_loge = null_loge, sig_ui = sig_ui, sig_tr = sig_tr,
             summary = summary_tbl),
        file.path(out_dir, "sim_benchmarks.rds"))

# Publication Figure 1: 3-panel simulation benchmark
df_est <- data.frame(
  Method = factor(rep(c("autoSurv (Joint ML)", "Naive TVC Cox (LOCF)"), each = n_rep_A),
                  levels = c("autoSurv (Joint ML)", "Naive TVC Cox (LOCF)")),
  Alpha = c(df_A$jm_alpha, df_A$cox_alpha)
)
p1 <- ggplot(df_est, aes(x = Method, y = Alpha, fill = Method)) +
  geom_hline(yintercept = alpha_true, linetype = "dashed", colour = "#c0392b", linewidth = 0.8) +
  geom_boxplot(width = 0.5, alpha = 0.8, outlier.size = 1.5) +
  scale_fill_manual(values = c("#1f618d", "#b0b8bf")) +
  labs(title = "A. Informative Dropout & Attenuation Bias",
       subtitle = sprintf("True alpha = %.2f (25 reps, N = 400)", alpha_true),
       x = NULL, y = expression(hat(alpha) ~ "(Log Hazard Ratio)")) +
  theme_minimal(base_size = 10.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

df_cov <- data.frame(
  Setting = factor(c("1-Bio\nautoSurv\n(Sand)", "1-Bio\nautoSurv\n(Obs)", "1-Bio\nNaive\nCox",
                     "4-Bio CR\nRisk 1\n(Sand)", "4-Bio CR\nRisk 2\n(Sand)"),
                   levels = c("1-Bio\nautoSurv\n(Sand)", "1-Bio\nautoSurv\n(Obs)", "1-Bio\nNaive\nCox",
                              "4-Bio CR\nRisk 1\n(Sand)", "4-Bio CR\nRisk 2\n(Sand)")),
  Coverage = c(100 * mean(df_A$jm_alpha_cov_s), 100 * mean(df_A$jm_alpha_cov_o),
               100 * mean(df_A$cox_alpha_cov), 100 * mean(df_B$a1_cov_s), 100 * mean(df_B$a2_cov_s)),
  Kind = c("autoSurv", "autoSurv", "Naive", "autoSurv", "autoSurv")
)
p2 <- ggplot(df_cov, aes(x = Setting, y = Coverage, fill = Kind)) +
  geom_col(width = 0.62, alpha = 0.9) +
  geom_hline(yintercept = 95, linetype = "dashed", colour = "#c0392b", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.0f%%", Coverage)), vjust = -0.4, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("autoSurv" = "#1f618d", "Naive" = "#b0b8bf")) +
  scale_y_continuous(limits = c(0, 108)) +
  labs(title = "B. Empirical 95% CI Coverage",
       subtitle = "Nominal 95% target (dashed)", x = NULL, y = "Coverage (%)") +
  theme_minimal(base_size = 10.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

df_val <- data.frame(
  Mode = factor(c("Null (100 reps)\nval_refit (UI)", "Null (100 reps)\ntrain_refit",
                  "Signal (30 reps)\nval_refit (UI)", "Signal (30 reps)\ntrain_refit"),
                levels = c("Null (100 reps)\nval_refit (UI)", "Null (100 reps)\ntrain_refit",
                           "Signal (30 reps)\nval_refit (UI)", "Signal (30 reps)\ntrain_refit")),
  Rate = c(100 * mean(null_ui), 100 * mean(null_tr), 100 * mean(sig_ui), 100 * mean(sig_tr)),
  Regime = c("Null (FWER)", "Null (FWER)", "Signal (Power)", "Signal (Power)")
)
p3 <- ggplot(df_val, aes(x = Mode, y = Rate, fill = Regime)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "#c0392b", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", Rate)), vjust = -0.4, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("Null (FWER)" = "#2e86c1", "Signal (Power)" = "#1e8449")) +
  scale_y_continuous(limits = c(0, 112)) +
  labs(title = "C. Disjoint-Patient Validation",
       subtitle = "5% nominal Type I error line", x = NULL, y = "Rejection Rate (%)") +
  theme_minimal(base_size = 10.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

fig1 <- (p1 | p2 | p3) + plot_layout(widths = c(1.0, 1.2, 1.1))
ggsave(file.path(out_dir, "fig1_surv_simulation.png"), fig1, width = 12.5, height = 4.2, dpi = 300)
ggsave(file.path(out_dir, "fig1_surv_simulation.pdf"), fig1, width = 12.5, height = 4.2)
cat("Saved fig1_surv_simulation.png/.pdf\n")
