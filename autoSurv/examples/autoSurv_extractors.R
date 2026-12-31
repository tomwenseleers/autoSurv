# Standard stats S3 extractor & prediction methods across survival and
# longitudinal submodels of a fitted joint model
sim <- sim_joint_surv(
  N = 150L, M = 1L, K_risk = 1L, alpha_val = 0.80, phi = -0.50, seed = 61L
)
fit <- joint_surv(
  long_data = sim$long_data, surv_data = sim$surv_data,
  biomarkers = "y1", long_covariates = "trt",
  surv_covariates = c("trt", "x_cont"),
  n_intervals = 4L, ncores = 1L
)

# Submodel coefficients and patient-clustered sandwich / observed vcov
coef(fit, component = "survival")
coef(fit, component = "longitudinal")
round(vcov(fit, component = "survival", type = "sandwich"), 4)
round(vcov(fit, component = "longitudinal", type = "observed"), 4)
c(nobs = nobs(fit), logLik = as.numeric(logLik(fit)))

# Formulas, terms, and stored model frames for each submodel
formula(fit, component = "survival")
formula(fit, component = "longitudinal")
attr(terms(fit, component = "survival"), "term.labels")
head(model.frame(fit, component = "survival"), 4)

# Relative hazard predictions (survival) & expected biomarker trajectory (longitudinal)
new_surv <- data.frame(trt = c(-0.5, 0.5), x_cont = c(0, 0))
predict(fit, newdata = new_surv, component = "survival", type = "response")

new_long <- data.frame(time = c(0, 2, 4), trt = c(0.5, 0.5, 0.5))
predict(fit, newdata = new_long, component = "longitudinal")

# Optional tidy / glance methods when 'generics' is installed
if (requireNamespace("generics", quietly = TRUE)) {
  head(generics::tidy(fit, conf.int = TRUE), 6)
  generics::glance(fit)
}
