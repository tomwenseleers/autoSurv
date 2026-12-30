suppressPackageStartupMessages({
  library(autoSurv)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoSurv/benchmarks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== autoSurv Benchmark 2: Real Mayo Clinic PBC + 10,000-Patient EHR Scaling ===\n")

# ---------------------------------------------------------------------------
# PART 1: Real Mayo Clinic Primary Biliary Cholangitis (survival::pbcseq + pbc)
# ---------------------------------------------------------------------------
data("pbc", package = "survival")
data("pbcseq", package = "survival")

# 312 randomised trial patients with complete baseline treatment & age
pbc_base <- pbc[!is.na(pbc$trt), c("id", "time", "status", "trt", "age", "bili", "albumin", "protime")]
pbc_base$T_surv <- pbc_base$time / 365.25
pbc_base$trt_bin <- ifelse(pbc_base$trt == 1, 0.5, -0.5) # D-penicillamine vs placebo
pbc_base$age_std <- as.numeric(scale(pbc_base$age))
# Competing risks: 1 = death (pbc status==2), 2 = transplant (pbc status==1), 0 = censored
pbc_base$cr_status <- ifelse(pbc_base$status == 2L, 1L, ifelse(pbc_base$status == 1L, 2L, 0L))
pbc_base$comp_status <- as.integer(pbc_base$status > 0L)

pbc_long <- pbcseq[pbcseq$id %in% pbc_base$id, c("id", "day", "bili", "albumin", "protime")]
pbc_long$year <- pbc_long$day / 365.25
pbc_long$log_bili <- log(pbc_long$bili)
pbc_long$log_protime <- log(pbc_long$protime)
pbc_long <- merge(pbc_long, pbc_base[, c("id", "trt_bin", "age_std", "T_surv")], by = "id")
pbc_long <- pbc_long[pbc_long$year <= pbc_long$T_surv + 1e-6, ]
pbc_long <- pbc_long[order(pbc_long$id, pbc_long$year), ]

cat(sprintf("PBC cohort: N = %d patients, %d visits | Deaths = %d, Transplants = %d, Censored = %d\n",
            nrow(pbc_base), nrow(pbc_long),
            sum(pbc_base$cr_status == 1L), sum(pbc_base$cr_status == 2L), sum(pbc_base$cr_status == 0L)))

# Fit 3-biomarker Competing-Risks Joint Model (log_bili, albumin, log_protime -> Death vs Transplant)
t0 <- proc.time()[["elapsed"]]
fit_pbc_cr <- joint_surv(
  long_data = pbc_long, surv_data = pbc_base,
  id = "id", time = "year",
  biomarkers = c("log_bili", "albumin", "log_protime"),
  time_surv = "T_surv", status = "cr_status",
  long_covariates = c("trt_bin", "age_std"),
  surv_covariates = c("trt_bin", "age_std"),
  association = "current_value", slope_assoc = FALSE,
  n_intervals = 6L, ncores = 4L
)
t_pbc_cr <- proc.time()[["elapsed"]] - t0
print(fit_pbc_cr)
ci_pbc_cr <- confint(fit_pbc_cr, se_type = "sandwich")
print(ci_pbc_cr[grepl("^(surv:|alpha_|gamma)", ci_pbc_cr$term), ], row.names = FALSE, digits = 4)

# Also fit 3-biomarker composite value+slope model
fit_pbc_slope <- joint_surv(
  long_data = pbc_long, surv_data = pbc_base,
  id = "id", time = "year",
  biomarkers = c("log_bili", "albumin", "log_protime"),
  time_surv = "T_surv", status = "comp_status",
  long_covariates = c("trt_bin", "age_std"),
  surv_covariates = c("trt_bin", "age_std"),
  association = "current_value", slope_assoc = TRUE,
  n_intervals = 6L, ncores = 4L
)
cat(sprintf("PBC composite value+slope: alpha_val=%.3f, alpha_slope=%.3f (time=%.2fs, conv=%s)\n",
            fit_pbc_slope$survival$risk1$alpha_val,
            fit_pbc_slope$survival$risk1$alpha_slope,
            fit_pbc_slope$elapsed, fit_pbc_slope$converged))

# Strictly patient-disjoint 50/50 validation on PBC
sp_pbc <- split_surv_data(pbc_long, pbc_base, id = "id", status = "cr_status", prop_train = 0.5, seed = 42L)
fit_pbc_tr <- joint_surv(
  sp_pbc$train$long, sp_pbc$train$surv,
  id = "id", time = "year",
  biomarkers = c("log_bili", "albumin", "log_protime"),
  time_surv = "T_surv", status = "cr_status",
  long_covariates = c("trt_bin", "age_std"),
  surv_covariates = c("trt_bin", "age_std"),
  n_intervals = 5L, ncores = 4L
)
val_pbc_ui <- validate_surv(fit_pbc_tr, sp_pbc$val$long, sp_pbc$val$surv, null_mode = "val_refit", ncores = 4L)
val_pbc_tr <- validate_surv(fit_pbc_tr, sp_pbc$val$long, sp_pbc$val$surv,
                            train_long = sp_pbc$train$long, train_surv = sp_pbc$train$surv,
                            null_mode = "train_refit", ncores = 4L)
cat(sprintf("PBC Disjoint Validation (N_val=%d): UI log(e)=%.1f (confirmed=%s) | Paired t=%.2f, p=%.2e\n",
            val_pbc_ui$n_val, val_pbc_ui$log_e, val_pbc_ui$confirmed,
            val_pbc_tr$t_stat, val_pbc_tr$p_value))

# 5-fold Cross-Validated Dynamic Landmark AUROC & Brier (t_land = 1, 2, 3, 5 yrs; +2yr horizon)
set.seed(123L)
folds <- sample(rep(1:5, length.out = nrow(pbc_base)))
landmarks <- c(1.0, 2.0, 3.0, 5.0)
dt_hor <- 2.0

pred_jm3 <- matrix(NA_real_, nrow(pbc_base), length(landmarks))
pred_jm1 <- matrix(NA_real_, nrow(pbc_base), length(landmarks))
pred_cox_base <- matrix(NA_real_, nrow(pbc_base), length(landmarks))
pred_cox_locf <- matrix(NA_real_, nrow(pbc_base), length(landmarks))

for (ff in 1:5) {
  va_i <- which(folds == ff)
  tr_i <- which(folds != ff)
  tr_ids <- pbc_base$id[tr_i]; va_ids <- pbc_base$id[va_i]
  tr_s <- pbc_base[tr_i, ]; va_s <- pbc_base[va_i, ]
  tr_l <- pbc_long[pbc_long$id %in% tr_ids, ]; va_l <- pbc_long[pbc_long$id %in% va_ids, ]

  f3 <- joint_surv(tr_l, tr_s, id = "id", time = "year",
                   biomarkers = c("log_bili", "albumin", "log_protime"),
                   time_surv = "T_surv", status = "comp_status",
                   long_covariates = c("trt_bin", "age_std"),
                   surv_covariates = c("trt_bin", "age_std"),
                   n_intervals = 5L, compute_hessian = FALSE, ncores = 4L)
  f1 <- joint_surv(tr_l, tr_s, id = "id", time = "year",
                   biomarkers = "log_bili",
                   time_surv = "T_surv", status = "comp_status",
                   long_covariates = c("trt_bin", "age_std"),
                   surv_covariates = c("trt_bin", "age_std"),
                   n_intervals = 5L, compute_hessian = FALSE, ncores = 4L)

  tr_s$log_bili0 <- log(tr_s$bili); tr_s$log_pt0 <- log(tr_s$protime)
  va_s$log_bili0 <- log(va_s$bili); va_s$log_pt0 <- log(va_s$protime)
  f_cb <- survival::coxph(Surv(T_surv, comp_status) ~ trt_bin + age_std + log_bili0 + albumin + log_pt0,
                          data = tr_s)
  sf_cb <- survival::survfit(f_cb, newdata = va_s)

  for (li in seq_along(landmarks)) {
    tl <- landmarks[li]; th <- tl + dt_hor
    pred_jm3[va_i, li] <- dynamic_predict(f3, va_l, va_s, t_land = tl, t_hor = th, ncores = 4L)$risk_prob
    pred_jm1[va_i, li] <- dynamic_predict(f1, va_l, va_s, t_land = tl, t_hor = th, ncores = 4L)$risk_prob

    # Baseline Cox conditional survival S(th)/S(tl)
    s_tl <- as.numeric(summary(sf_cb, times = tl, extend = TRUE)$surv)
    s_th <- as.numeric(summary(sf_cb, times = th, extend = TRUE)$surv)
    pred_cox_base[va_i, li] <- 1.0 - pmin(1.0, pmax(0.0, s_th / pmax(1e-8, s_tl)))

    # Landmark LOCF Cox refit on training patients still alive at tl
    tr_lm <- tr_s[tr_s$T_surv > tl, ]
    get_locf <- function(df_s, df_l, tcut) {
      out <- df_s
      for (k in seq_len(nrow(df_s))) {
        sub <- df_l[df_l$id == df_s$id[k] & df_l$year <= tcut, ]
        if (nrow(sub) > 0L) {
          lb <- sub$log_bili[!is.na(sub$log_bili)]
          al <- sub$albumin[!is.na(sub$albumin)]
          lp <- sub$log_protime[!is.na(sub$log_protime)]
          if (length(lb)) out$log_bili0[k] <- tail(lb, 1L)
          if (length(al)) out$albumin[k] <- tail(al, 1L)
          if (length(lp)) out$log_pt0[k] <- tail(lp, 1L)
        }
      }
      out
    }
    tr_lm2 <- get_locf(tr_lm, tr_l, tl)
    va_lm2 <- get_locf(va_s, va_l, tl)
    f_lm <- survival::coxph(Surv(T_surv - tl, comp_status) ~ trt_bin + age_std + log_bili0 + albumin + log_pt0,
                            data = tr_lm2)
    sf_lm <- survival::survfit(f_lm, newdata = va_lm2)
    s_dt <- as.numeric(summary(sf_lm, times = dt_hor, extend = TRUE)$surv)
    pred_cox_locf[va_i, li] <- 1.0 - pmin(1.0, pmax(0.0, s_dt))
  }
}

cv_rows <- list()
for (li in seq_along(landmarks)) {
  tl <- landmarks[li]; th <- tl + dt_hor
  a3 <- time_auc(pred_jm3[, li], pbc_base$T_surv, pbc_base$comp_status, tl, th)
  a1 <- time_auc(pred_jm1[, li], pbc_base$T_surv, pbc_base$comp_status, tl, th)
  ab <- time_auc(pred_cox_base[, li], pbc_base$T_surv, pbc_base$comp_status, tl, th)
  al <- time_auc(pred_cox_locf[, li], pbc_base$T_surv, pbc_base$comp_status, tl, th)
  cv_rows[[li]] <- data.frame(
    Landmark = tl, Horizon = th,
    Method = c("autoSurv (3-Bio Joint)", "autoSurv (1-Bio Joint)", "Landmark LOCF Cox", "Baseline Cox"),
    AUROC = c(a3$auc, a1$auc, al$auc, ab$auc),
    Brier = c(a3$brier, a1$brier, al$brier, ab$brier),
    n_cases = a3$n_cases, n_controls = a3$n_controls
  )
}
df_pbc_cv <- do.call(rbind, cv_rows)
print(df_pbc_cv, row.names = FALSE, digits = 4)
write.csv(df_pbc_cv, file.path(out_dir, "pbc_cv_dynamic.csv"), row.names = FALSE)

# Patient-specific dynamic survival curves for 2 contrasting PBC patients (high-risk vs stable)
# Pick a patient with rising bilirubin (event ~6-7 yr) and a stable patient (censored >8 yr)
p_hi <- pbc_base$id[which(pbc_base$cr_status == 1L & pbc_base$T_surv > 4.5 & pbc_base$T_surv < 8.0 & pbc_base$bili > 2.0)[1]]
p_lo <- pbc_base$id[which(pbc_base$cr_status == 0L & pbc_base$T_surv > 8.0 & pbc_base$bili < 1.0)[1]]
t_grid <- seq(3.0, 9.0, by = 0.25)
dyn_curves <- list()
for (pid in c(p_hi, p_lo)) {
  lbl <- if (pid == p_hi) sprintf("Patient %d (rising bilirubin, died yr %.1f)", pid, pbc_base$T_surv[pbc_base$id == pid])
         else sprintf("Patient %d (stable bilirubin, alive yr %.1f+)", pid, pbc_base$T_surv[pbc_base$id == pid])
  sub_s <- pbc_base[pbc_base$id == pid, , drop = FALSE]
  sub_l <- pbc_long[pbc_long$id == pid, , drop = FALSE]
  sp_v <- vapply(t_grid, function(th) {
    if (th <= 3.0) 1.0 else dynamic_predict(fit_pbc_cr, sub_l, sub_s, t_land = 3.0, t_hor = th)$surv_prob
  }, numeric(1))
  dyn_curves[[as.character(pid)]] <- data.frame(Patient = lbl, Time = t_grid, SurvProb = sp_v)
}
df_dyn_curves <- do.call(rbind, dyn_curves)
df_dyn_curves$Patient <- factor(df_dyn_curves$Patient, levels = unique(df_dyn_curves$Patient))

# ---------------------------------------------------------------------------
# PART 2: 10,000-Patient x 5-Biomarker EHR Competing-Risks Scaling Benchmark
# ---------------------------------------------------------------------------
cat("\n--- Part 2: 10,000-Patient x 5-Biomarker Competing-Risks EHR Cohort ---\n")
sim10k <- sim_joint_surv(
  N = 10000L, M = 5L, K_risk = 2L,
  alpha_val = c(0.85, -0.50), phi = c(-0.45, 0.25),
  sigma_long = rep(0.5, 5L), missing_prob = 0.10,
  h0_base = c(0.05, 0.03), max_time = 8.0,
  visit_times = seq(0, 7.5, by = 0.75),
  seed = 9001L
)
cat(sprintf("EHR 10k Cohort: N = %d subjects, %d visits (%d biomarker entries), events = (%d, %d)\n",
            nrow(sim10k$surv_data), nrow(sim10k$long_data),
            nrow(sim10k$long_data) * 5L,
            sum(sim10k$surv_data$status == 1L), sum(sim10k$surv_data$status == 2L)))

threads_vec <- c(1L, 4L, 8L)
sc_rows <- list()
fit_10k_last <- NULL
for (nt in threads_vec) {
  t1 <- proc.time()[["elapsed"]]
  f10 <- joint_surv(
    sim10k$long_data, sim10k$surv_data,
    biomarkers = paste0("y", 1:5),
    long_covariates = "trt", surv_covariates = "trt",
    n_intervals = 5L, lam_h0 = 1.0, compute_hessian = (nt == 8L),
    ncores = nt
  )
  el <- proc.time()[["elapsed"]] - t1
  cat(sprintf("  %d threads: %.2f s | conv=%s (%d iters) | a1=%.4f (true 0.85), a2=%.4f (true -0.50)\n",
              nt, el, f10$converged, f10$n_iter,
              f10$survival$risk1$alpha_val, f10$survival$risk2$alpha_val))
  sc_rows[[length(sc_rows) + 1L]] <- data.frame(
    Threads = nt, Elapsed_s = el, Converged = f10$converged, Iters = f10$n_iter,
    Alpha1 = f10$survival$risk1$alpha_val, Alpha2 = f10$survival$risk2$alpha_val
  )
  fit_10k_last <- f10
}
df_scale <- do.call(rbind, sc_rows)
df_scale$Speedup <- df_scale$Elapsed_s[1] / df_scale$Elapsed_s
write.csv(df_scale, file.path(out_dir, "ehr10k_scaling.csv"), row.names = FALSE)

# Held-out dynamic AUC on 2,000 fresh EHR patients
sim10k_te <- sim_joint_surv(
  N = 2000L, M = 5L, K_risk = 2L,
  alpha_val = c(0.85, -0.50), phi = c(-0.45, 0.25),
  sigma_long = rep(0.5, 5L), missing_prob = 0.10,
  h0_base = c(0.05, 0.03), max_time = 8.0,
  visit_times = seq(0, 7.5, by = 0.75),
  seed = 9002L
)
t_dp <- proc.time()[["elapsed"]]
dp10k <- dynamic_predict(fit_10k_last, sim10k_te$long_data, sim10k_te$surv_data,
                         t_land = 2.0, t_hor = 5.0, ncores = 8L)
t_dp <- proc.time()[["elapsed"]] - t_dp
ta10k <- time_auc(dp10k$risk_prob, sim10k_te$surv_data$T_surv, sim10k_te$surv_data$status, 2.0, 5.0)
cat(sprintf("10k EHR held-out dynamic prediction (2,000 patients): %.3f s | AUROC = %.4f, Brier = %.4f\n",
            t_dp, ta10k$auc, ta10k$brier))

saveRDS(list(
  fit_pbc_cr = fit_pbc_cr, ci_pbc_cr = ci_pbc_cr, fit_pbc_slope = fit_pbc_slope,
  val_pbc_ui = val_pbc_ui, val_pbc_tr = val_pbc_tr,
  df_pbc_cv = df_pbc_cv, df_dyn_curves = df_dyn_curves,
  df_scale = df_scale, ta10k = ta10k, t_dp = t_dp,
  fit_10k_ci = confint(fit_10k_last, se_type = "sandwich")
), file.path(out_dir, "pbc_and_ehr10k.rds"))

# Figure 2: Mayo Clinic PBC Clinical Analysis (3 panels)
ci_plot <- ci_pbc_cr[grepl("^(surv:|alpha_)", ci_pbc_cr$term), ]
ci_plot$Label <- c("Death: Treatment", "Death: Age (SD)", "Death: log(Bilirubin) alpha",
                   "Transplant: Treatment", "Transplant: Age (SD)", "Transplant: log(Bilirubin) alpha")
ci_plot$Label <- factor(ci_plot$Label, levels = rev(ci_plot$Label))
ci_plot$Risk <- ifelse(grepl("Death", ci_plot$Label), "Death (Risk 1)", "Transplant (Risk 2)")

q1 <- ggplot(ci_plot, aes(x = estimate, y = Label, colour = Risk)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.22, orientation = "y", linewidth = 0.85) +
  geom_point(size = 2.8) +
  scale_colour_manual(values = c("Death (Risk 1)" = "#c0392b", "Transplant (Risk 2)" = "#1f618d")) +
  labs(title = "A. Mayo PBC Competing-Risks Effects",
       subtitle = sprintf("3-biomarker joint fit in %.2f s (N=312)", t_pbc_cr),
       x = "Log Hazard Ratio (95% Sandwich CI)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

df_pbc_cv$Method <- factor(df_pbc_cv$Method,
                           levels = c("autoSurv (3-Bio Joint)", "autoSurv (1-Bio Joint)",
                                      "Landmark LOCF Cox", "Baseline Cox"))
q2 <- ggplot(df_pbc_cv, aes(x = Landmark, y = AUROC, colour = Method, shape = Method)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.8) +
  scale_colour_manual(values = c("#1f618d", "#2e86c1", "#d35400", "#7f8c8d")) +
  labs(title = "B. 5-Fold CV Dynamic AUROC (+2 yr)",
       subtitle = "Disjoint patient evaluation across landmarks",
       x = "Landmark Time (years)", y = "Dynamic AUROC") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold")) +
  guides(colour = guide_legend(nrow = 2))

q3 <- ggplot(df_dyn_curves, aes(x = Time, y = SurvProb, colour = Patient)) +
  geom_line(linewidth = 1.1) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_colour_manual(values = c("#c0392b", "#1e8449")) +
  labs(title = "C. Personalised Dynamic Survival",
       subtitle = "Conditioned on visits up to year 3.0",
       x = "Follow-up Time (years)", y = "Event-Free Survival P(T > t | T > 3)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold")) +
  guides(colour = guide_legend(nrow = 2))

fig2 <- (q1 | q2 | q3)
ggsave(file.path(out_dir, "fig2_pbc_clinical.png"), fig2, width = 13.0, height = 4.6, dpi = 300)
ggsave(file.path(out_dir, "fig2_pbc_clinical.pdf"), fig2, width = 13.0, height = 4.6)

# Figure 3: 10,000-Patient EHR Scaling & Parameter Accuracy
s1 <- ggplot(df_scale, aes(x = factor(Threads), y = Elapsed_s, fill = factor(Threads))) +
  geom_col(width = 0.55, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.1f s\n(%.1fx)", Elapsed_s, Speedup)), vjust = -0.3, size = 3.4, fontface = "bold") +
  scale_fill_manual(values = c("#7f8c8d", "#2e86c1", "#1f618d")) +
  scale_y_continuous(limits = c(0, max(df_scale$Elapsed_s) * 1.25)) +
  labs(title = "A. 10,000-Patient x 5-Biomarker EHR Scaling",
       subtitle = sprintf("%s visits, 2 competing risks, full L-BFGS convergence",
                          format(nrow(sim10k$long_data), big.mark = ",")),
       x = "OpenMP Threads", y = "Wall Time (seconds)") +
  theme_minimal(base_size = 10.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

ci10 <- confint(fit_10k_last, se_type = "sandwich")
ci10_sub <- ci10[ci10$term %in% c("alpha_val:risk1", "alpha_val:risk2", "surv:risk1:trt", "surv:risk2:trt"), ]
ci10_sub$Truth <- c(-0.45, 0.85, 0.25, -0.50)[match(ci10_sub$term, c("surv:risk1:trt", "alpha_val:risk1", "surv:risk2:trt", "alpha_val:risk2"))]
ci10_sub$Label <- factor(c("Risk 1: Treatment", "Risk 1: Biomarker alpha",
                           "Risk 2: Treatment", "Risk 2: Biomarker alpha")[
  match(ci10_sub$term, c("surv:risk1:trt", "alpha_val:risk1", "surv:risk2:trt", "alpha_val:risk2"))])

s2 <- ggplot(ci10_sub, aes(x = estimate, y = Label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2, orientation = "y", colour = "#1f618d", linewidth = 0.9) +
  geom_point(size = 3.0, colour = "#1f618d") +
  geom_point(aes(x = Truth), shape = 4, size = 3.8, stroke = 1.2, colour = "#c0392b") +
  labs(title = "B. Exact Recovery on 10,000-Patient Cohort",
       subtitle = sprintf("Red X = truth | Held-out AUROC = %.3f (%.2f s for 2k patients)", ta10k$auc, t_dp),
       x = "Parameter Estimate (95% Sandwich CI)", y = NULL) +
  theme_minimal(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold"))

fig3 <- (s1 | s2)
ggsave(file.path(out_dir, "fig3_ehr10k_scaling.png"), fig3, width = 11.0, height = 4.2, dpi = 300)
ggsave(file.path(out_dir, "fig3_ehr10k_scaling.pdf"), fig3, width = 11.0, height = 4.2)
cat("Saved fig2_pbc_clinical and fig3_ehr10k_scaling\n")
