# Fast Multivariate Joint Longitudinal-Survival & Competing-Risks Models

Fits exact marginalised joint models linking \\M \ge 1\\ longitudinal
biomarkers (sharing a correlated random intercept and random slope) to
one or more competing time-to-event risks via a piecewise-exponential
baseline hazard with Fellner-Schall REML smoothness calibration. Exact
Gaussian-conjugate adaptive 2-D Gauss-Hermite quadrature (49 tensor
nodes centered on each patient's closed-form longitudinal posterior) and
analytical Fisher-identity gradients run in compiled C++17 OpenMP L-BFGS
to full convergence.

## Usage

``` r
joint_surv(
  long_data,
  surv_data,
  id = "id",
  time = "time",
  biomarkers = "y",
  time_surv = "T_surv",
  status = "status",
  long_covariates = NULL,
  surv_covariates = NULL,
  association = c("current_value", "shared_re"),
  slope_assoc = FALSE,
  n_intervals = 5L,
  knots = NULL,
  lam_h0 = "reml",
  lam_ridge = 1e-04,
  fix_alpha = FALSE,
  compute_hessian = TRUE,
  max_iter = 250L,
  tol = 1e-05,
  ncores = 1L
)
```

## Arguments

- long_data:

  A \`data.frame\` of repeated longitudinal measurements.

- surv_data:

  A \`data.frame\` with one row per subject containing survival time,
  event status, and baseline survival covariates.

- id:

  Character name of the subject identifier column present in both
  \`long_data\` and \`surv_data\`.

- time:

  Character name of the longitudinal visit-time column in \`long_data\`.

- biomarkers:

  Character vector of \\M \ge 1\\ longitudinal outcome column names in
  \`long_data\` (missing entries \`NA\` are natively skipped).

- time_surv:

  Character name of the event/censoring time column in \`surv_data\`.

- status:

  Character name of the integer event indicator column in \`surv_data\`
  (\`0\` = right-censored, \`1..K\` = competing event types).

- long_covariates:

  Optional character vector of baseline covariates in \`long_data\`
  (default \`NULL\`; intercept and visit time are always included).

- surv_covariates:

  Optional character vector of baseline survival covariates in
  \`surv_data\` (default \`NULL\`).

- association:

  Character: \`"current_value"\` (default; links survival hazard to the
  noise-free primary biomarker trajectory \\m\_{i,1}(t) =
  \mu\_{i,1}(t) + b\_{i,0} + b\_{i,1} t\\) or \`"shared_re"\` (links
  directly to the centred latent trajectory \\b\_{i,0} + b\_{i,1} t\\).

- slope_assoc:

  Logical; if \`TRUE\`, additionally includes the latent progression
  slope \\m'\_{i,1}(t)\\ (or \\b\_{i,1}\\) in the hazard predictor
  (default \`FALSE\`).

- n_intervals:

  Integer number of piecewise-exponential baseline-hazard intervals
  (default \`5L\`, knots placed at event-time quantiles).

- knots:

  Optional explicit numeric vector of interval boundary knots of length
  \`n_intervals + 1\` (starting at \`0\`).

- lam_h0:

  Numeric smoothness penalty on adjacent log baseline hazards, or
  \`"reml"\` (default) for automatic Fellner-Schall REML calibration.

- lam_ridge:

  Mild ridge regularisation for numerical stability (default \`1e-4\`).

- fix_alpha:

  Logical; if \`TRUE\`, constrains all longitudinal-survival association
  parameters \\\alpha = 0\\ (used for null models in
  \[validate_surv()\]).

- compute_hessian:

  Logical; compute observed Hessian and Huber-White sandwich covariance
  matrix (default \`TRUE\`).

- max_iter:

  Maximum L-BFGS iterations (default \`250L\`).

- tol:

  Convergence tolerance on maximum gradient magnitude (default
  \`1e-5\`).

- ncores:

  Number of OpenMP threads (default \`1L\`).

## Value

An object of class \`"autoSurv"\` containing parameter estimates, exact
observed and subject-clustered Huber-White sandwich covariances,
posterior random effects, knots, log-likelihood, and convergence
diagnostics.
