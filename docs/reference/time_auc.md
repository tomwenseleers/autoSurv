# Landmark Time-Dependent AUROC and Brier Score

Evaluates dynamic discrimination (incident/cumulative AUROC via
concordant pairs among subjects still at risk at \`t_land\`) and Brier
score on subjects whose outcome by \`t_hor\` is observed (event in
\`(t_land, t_hor\]\` vs. known event-free beyond \`t_hor\`).

## Usage

``` r
time_auc(risk_prob, T_surv, status, t_land, t_hor)
```

## Arguments

- risk_prob:

  Predicted event probability \`1 - P(T \> t_hor \| T \> t_land)\` for
  subjects at risk at \`t_land\`.

- T_surv:

  Observed event/censoring times.

- status:

  Event status (\`\> 0\` for any event, \`0\` for censored).

- t_land:

  Landmark time.

- t_hor:

  Horizon time.

## Value

A list with \`auc\`, \`brier\`, \`n_cases\`, and \`n_controls\`.
