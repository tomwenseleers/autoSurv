# Plot Joint Model Baseline Hazard or Association Effects

Produces publication-ready \`ggplot2\` diagnostics for a fitted
\`"autoSurv"\` object: \`"hazard"\` plots piecewise baseline hazards
across competing risks, and \`"forest"\` plots survival & association
log-hazard ratios with 95 Huber-White sandwich CIs.

## Usage

``` r
# S3 method for class 'autoSurv'
plot(x, type = c("forest", "hazard"), se_type = c("sandwich", "observed"), ...)
```

## Arguments

- x:

  Fitted \`"autoSurv"\` object.

- type:

  \`"forest"\` (default) or \`"hazard"\`.

- se_type:

  \`"sandwich"\` or \`"observed"\`.

- ...:

  Unused.

## Value

A \`ggplot\` object (requires \`ggplot2\`).
