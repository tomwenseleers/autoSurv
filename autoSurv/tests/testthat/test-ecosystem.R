test_that("autoSurv coef, vcov, emmeans, and marginaleffects work for survival and longitudinal submodels", {
  set.seed(13)
  sim <- sim_joint_surv(N = 80L, M = 1L, alpha_val = 0.7, seed = 13L)
  fit <- joint_surv(
    long_data = sim$long_data, surv_data = sim$surv_data,
    id = "id", time = "time", biomarkers = "y1",
    time_surv = "T_surv", status = "status",
    long_covariates = "trt", surv_covariates = c("trt", "x_cont"),
    n_intervals = 4L, ncores = 1L
  )

  expect_true(all(c("trt", "x_cont") %in% names(coef(fit, component = "survival"))))
  expect_equal(dim(vcov(fit, component = "survival")), c(2L, 2L))
  expect_true(is.finite(as.numeric(logLik(fit))))

  if (requireNamespace("emmeans", quietly = TRUE)) {
    em_s <- as.data.frame(emmeans::emmeans(fit, ~ trt, at = list(trt = c(-0.5, 0.5)), component = "survival"))
    expect_equal(nrow(em_s), 2L)
    em_l <- as.data.frame(emmeans::emmeans(fit, ~ trt, at = list(trt = c(-0.5, 0.5)), component = "longitudinal"))
    expect_equal(nrow(em_l), 2L)
  }
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    sl <- as.data.frame(marginaleffects::avg_slopes(fit, variables = "x_cont"))
    expect_true(is.finite(sl$estimate) && is.finite(sl$std.error))
    cmp <- as.data.frame(marginaleffects::avg_comparisons(fit, variables = "trt"))
    expect_true(is.finite(cmp$estimate) && is.finite(cmp$std.error))
  }
})
