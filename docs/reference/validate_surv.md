# Patient-Disjoint Universal Inference & Paired Predictive Validation

Tests the composite null hypothesis of zero longitudinal-survival
association (\\H_0: \alpha = \mathbf{0}\\) on strictly disjoint
validation patients:

- \`null_mode = "val_refit"\` (default): Exact Universal Inference
  split-likelihood-ratio e-value (Wasserman et al., 2020), refitting the
  null model (\\\alpha = 0\\) by MLE on the held-out validation cohort.
  Guarantees exact finite-sample Type I error \\\le \alpha\\ (\`e_val
  \>= 1/alpha\`).

- \`null_mode = "train_refit"\`: Paired patient-level out-of-sample
  log-likelihood improvement comparing the trained full vs. trained null
  model via one-sided paired t-test and split-LRT.

## Usage

``` r
validate_surv(
  fit_train,
  val_long,
  val_surv,
  train_long = NULL,
  train_surv = NULL,
  fit_null_train = NULL,
  null_mode = c("val_refit", "train_refit"),
  alpha = 0.05,
  ncores = 1L
)
```

## Arguments

- fit_train:

  Fitted \`"autoSurv"\` model trained on \`split\$train\`.

- val_long:

  Validation longitudinal \`data.frame\` (disjoint patients).

- val_surv:

  Validation survival \`data.frame\` (disjoint patients).

- train_long:

  Optional training longitudinal \`data.frame\` (required if \`null_mode
  = "train_refit"\` and \`fit_null_train\` is not supplied).

- train_surv:

  Optional training survival \`data.frame\`.

- fit_null_train:

  Optional pre-fitted null model (\`fix_alpha = TRUE\`) on the training
  cohort.

- null_mode:

  \`"val_refit"\` (exact UI e-value) or \`"train_refit"\` (paired
  out-of-sample test).

- alpha:

  Significance level (default \`0.05\`).

- ncores:

  OpenMP threads (default \`1L\`).

## Value

A list with \`null_mode\`, \`log_e\`, \`e_value\`, \`p_value\`,
\`confirmed\`, \`mean_delta_ll\`, \`n_val\`, and \`delta_ll\`.
