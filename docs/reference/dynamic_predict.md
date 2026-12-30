# Exact Posterior-Averaged Landmark Dynamic Survival Predictions

Given longitudinal measurements collected up to landmark time
\\t\_{\text{land}}\\ for subjects still event-free at
\\t\_{\text{land}}\\, computes exact posterior-averaged conditional
survival probabilities \\P(T_i \> t\_{\text{hor}} \mid T_i \>
t\_{\text{land}}, \mathbf{Y}\_i(t \le t\_{\text{land}}))\\ using
49-point adaptive 2-D Gauss-Hermite quadrature centered on each
patient's conjugate longitudinal posterior.

## Usage

``` r
dynamic_predict(object, long_data, surv_data, t_land, t_hor, ncores = 1L)
```

## Arguments

- object:

  Fitted \`"autoSurv"\` model.

- long_data:

  Longitudinal \`data.frame\` for prediction subjects (only rows with
  \`time \<= t_land\` are used).

- surv_data:

  Baseline survival \`data.frame\` (one row per subject).

- t_land:

  Numeric scalar or vector of landmark times.

- t_hor:

  Numeric scalar or vector of prediction horizon times (\`t_hor \>
  t_land\`).

- ncores:

  Number of OpenMP threads (default \`1L\`).

## Value

A \`data.frame\` with columns \`id\`, \`t_land\`, \`t_hor\`,
\`surv_prob\`, and \`risk_prob\` (\`1 - surv_prob\`).
