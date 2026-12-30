# Strictly Patient-Disjoint Train/Validation Split for Joint Models

Splits subjects (along with all their longitudinal visits) into disjoint
training and validation cohorts, stratified by event status.

## Usage

``` r
split_surv_data(
  long_data,
  surv_data,
  id = "id",
  status = "status",
  prop_train = 0.5,
  seed = NULL
)
```

## Arguments

- long_data:

  Longitudinal \`data.frame\`.

- surv_data:

  Survival \`data.frame\` (one row per subject).

- id:

  Subject ID column name.

- status:

  Event status column name (used for stratification).

- prop_train:

  Fraction of subjects assigned to training (default \`0.5\`).

- seed:

  Optional integer random seed.

## Value

A list with \`train\` (\`list(long, surv)\`), \`val\` (\`list(long,
surv)\`), \`train_ids\`, and \`val_ids\`.
