# Simulate Multivariate Joint Longitudinal-Survival & Competing-Risks Data

Generates realistic clinical cohorts with \\M \ge 1\\ correlated
longitudinal biomarkers, informative dropout driven by exact inverse-CDF
event times under the true shared-trajectory hazard, competing risks,
and administrative right-censoring.

## Usage

``` r
sim_joint_surv(
  N = 400L,
  M = 1L,
  K_risk = 1L,
  alpha_val = NULL,
  phi = NULL,
  beta_long = NULL,
  sigma_long = NULL,
  D_ranef = matrix(c(0.8, 0.12, 0.12, 0.16), 2L, 2L),
  gamma0 = NULL,
  gamma1 = NULL,
  h0_base = NULL,
  max_time = 8,
  visit_times = seq(0, 7.5, by = 0.75),
  missing_prob = 0,
  seed = 42L
)
```

## Arguments

- N:

  Number of subjects (default \`400L\`).

- M:

  Number of correlated longitudinal biomarkers (default \`1L\`).

- K_risk:

  Number of competing event types (default \`1L\`).

- alpha_val:

  Numeric vector of length \`K_risk\` giving true current-value
  association parameters (default \`0.8\` for \`K_risk = 1\`).

- phi:

  Numeric vector of length \`K_risk\` giving true treatment/covariate
  log-hazard ratios (default \`-0.5\`).

- beta_long:

  Optional \\3 \times M\\ matrix of longitudinal fixed effects (rows:
  intercept, time slope, binary covariate \`trt\`).

- sigma_long:

  Residual measurement-error SD per biomarker (default \`0.5\`).

- D_ranef:

  \\2 \times 2\\ covariance matrix of subject random intercept and slope
  \`(b0, b1)\`.

- gamma0:

  Loading vector of length \`M\` on \`b0\` (\`gamma0\[1\] = 1\`).

- gamma1:

  Loading vector of length \`M\` on \`b1 \* t\` (\`gamma1\[1\] = 1\`).

- h0_base:

  Baseline hazard level per risk (default \`0.08\`).

- max_time:

  Administrative follow-up horizon (default \`8.0\`).

- visit_times:

  Numeric vector of scheduled longitudinal visit times.

- missing_prob:

  Entry-level biomarker missingness probability (default \`0\`).

- seed:

  Optional integer random seed.

## Value

A list with \`long_data\`, \`surv_data\`, \`truth\`, and \`b_true\`.
