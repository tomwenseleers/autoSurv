# Getting Started with autoSurv

`autoSurv` fits multivariate joint longitudinal-survival and
competing-risks models using **exact Gaussian-conjugate adaptive 2-D
Gauss-Hermite quadrature**, **analytical Fisher-identity gradients**,
**Fellner-Schall REML baseline-hazard smoothing**, and compiled **C++17
OpenMP L-BFGS**.

## Quick Example: Multivariate Biomarkers & Competing Risks

``` r

library(autoSurv)

sim <- sim_joint_surv(
  N = 300L, M = 3L, K_risk = 2L,
  alpha_val = c(0.85, -0.55), phi = c(-0.5, 0.25),
  missing_prob = 0.10, seed = 101L
)

fit <- joint_surv(
  long_data = sim$long_data,
  surv_data = sim$surv_data,
  biomarkers = c("y1", "y2", "y3"),
  long_covariates = "trt",
  surv_covariates = "trt",
  n_intervals = 5L,
  ncores = 2L
)
print(fit)
#> autoSurv Joint Longitudinal-Survival Model (N = 300 subjects, 1587 visits)
#>   Biomarkers (M = 3): y1, y2, y3 | Competing risks (K = 2) | Association: current_value
#>   Log-likelihood: -4320.40 | lam_h0: 30.515 | Converged: TRUE (48 iters, 3.020 s)
#>   Survival associations (alpha):
#>     Risk 1: alpha_val = 0.8887
#>     Risk 2: alpha_val = -0.4154
```

## Calibrated Huber-White Sandwich Confidence Intervals

``` r

ci <- confint(fit, se_type = "sandwich")
ci[grepl("^(surv:|alpha_)", ci$term), c("term", "estimate", "se", "lower", "upper", "p_value")]
#>               term   estimate         se      lower      upper      p_value
#> 25  surv:risk1:trt -0.8583797 0.18611964 -1.2231675 -0.4935919 3.988554e-06
#> 26 alpha_val:risk1  0.8886809 0.08113280  0.7296635  1.0476983 6.399156e-28
#> 32  surv:risk2:trt -0.3311302 0.33099553 -0.9798695  0.3176091 3.171137e-01
#> 33 alpha_val:risk2 -0.4154336 0.07140837 -0.5553914 -0.2754757 5.965751e-09
```

## Exact Landmark Dynamic Survival Predictions

``` r

pred <- dynamic_predict(fit, sim$long_data, sim$surv_data, t_land = 2.0, t_hor = 5.0)
time_auc(pred$risk_prob, sim$surv_data$T_surv, sim$surv_data$status, t_land = 2.0, t_hor = 5.0)
#> $auc
#> [1] 0.7311111
#> 
#> $brier
#> [1] 0.2101099
#> 
#> $n_cases
#> [1] 72
#> 
#> $n_controls
#> [1] 75
```

## Strictly Patient-Disjoint Universal Inference Validation

``` r

sp <- split_surv_data(sim$long_data, sim$surv_data, prop_train = 0.5, seed = 7L)
fit_tr <- joint_surv(sp$train$long, sp$train$surv,
                     biomarkers = c("y1", "y2", "y3"),
                     long_covariates = "trt", surv_covariates = "trt", ncores = 2L)
val_ui <- validate_surv(fit_tr, sp$val$long, sp$val$surv, null_mode = "val_refit")
cat(sprintf("Exact UI log(e) = %.2f | Confirmed = %s\n", val_ui$log_e, val_ui$confirmed))
#> Exact UI log(e) = 29.73 | Confirmed = TRUE
```

## `emmeans`, `marginaleffects` & `broom` Interoperability

Fitted `autoSurv` objects expose standard
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html), `emmeans`,
`marginaleffects`, and
[`generics::tidy()`](https://generics.r-lib.org/reference/tidy.html) /
`glance()` S3 methods for both the survival (`component = "survival"`)
and longitudinal (`component = "longitudinal"`) submodels:

``` r

emmeans::emmeans(fit, ~ trt, at = list(trt = c(-0.5, 0.5)), component = "survival")
#>   trt emmean     SE  df asymp.LCL asymp.UCL
#>  -0.5  0.429 0.0931 Inf     0.247     0.612
#>   0.5 -0.429 0.0931 Inf    -0.612    -0.247
#> 
#> Results are given on the log (not the response) scale. 
#> Confidence level used: 0.95
emmeans::emmeans(fit, ~ trt, at = list(trt = c(-0.5, 0.5)), component = "longitudinal")
#>   trt emmean     SE  df asymp.LCL asymp.UCL
#>  -0.5  1.264 0.0953 Inf     1.078     1.451
#>   0.5  0.715 0.0990 Inf     0.521     0.909
#> 
#> Confidence level used: 0.95
marginaleffects::avg_comparisons(fit, variables = "trt")
#> 
#>  Estimate Std. Error     z Pr(>|z|)    S  2.5 % 97.5 %
#>    -0.622      0.107 -5.82   <0.001 27.3 -0.831 -0.412
#> 
#> Term: trt
#> Type: response
#> Comparison: +1
```
