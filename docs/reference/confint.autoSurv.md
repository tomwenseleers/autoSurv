# Calibrated Confidence Intervals for Joint Longitudinal-Survival Models

Computes Wald confidence intervals for longitudinal fixed effects,
survival hazard coefficients, and biomarker-survival association
parameters (\\\alpha\\) using either the exact observed marginal
information matrix or the subject-clustered Huber-White sandwich
covariance matrix.

## Usage

``` r
# S3 method for class 'autoSurv'
confint(
  object,
  parm = NULL,
  level = 0.95,
  se_type = c("sandwich", "observed"),
  ...
)
```

## Arguments

- object:

  Fitted \`"autoSurv"\` model.

- parm:

  Optional character vector of parameter names (or regex patterns) to
  subset. Defaults to survival and association parameters plus
  longitudinal fixed effects.

- level:

  Confidence level (default \`0.95\`).

- se_type:

  \`"sandwich"\` (default, robust subject-clustered Huber-White) or
  \`"observed"\` (exact inverse observed marginal Hessian).

- ...:

  Unused.

## Value

A \`data.frame\` with columns \`term\`, \`estimate\`, \`se\`, \`lower\`,
\`upper\`, \`z\`, and \`p_value\`.
