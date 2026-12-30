# Standard Extractor & Prediction Methods for autoSurv

Standard Extractor & Prediction Methods for autoSurv

## Usage

``` r
# S3 method for class 'autoSurv'
coef(
  object,
  component = c("survival", "longitudinal", "all"),
  risk = 1L,
  biomarker = 1L,
  ...
)

# S3 method for class 'autoSurv'
vcov(
  object,
  component = c("survival", "longitudinal", "all"),
  type = c("sandwich", "observed"),
  risk = 1L,
  biomarker = 1L,
  ...
)

# S3 method for class 'autoSurv'
predict(
  object,
  newdata = NULL,
  component = c("survival", "longitudinal"),
  type = c("response", "link"),
  risk = 1L,
  biomarker = 1L,
  ...
)

# S3 method for class 'autoSurv'
nobs(object, ...)

# S3 method for class 'autoSurv'
logLik(object, ...)

# S3 method for class 'autoSurv'
formula(x, component = c("survival", "longitudinal"), ...)

# S3 method for class 'autoSurv'
terms(x, component = c("survival", "longitudinal"), ...)

# S3 method for class 'autoSurv'
model.frame(formula, component = c("survival", "longitudinal"), ...)
```

## Arguments

- object, x, formula:

  A fitted `"autoSurv"` object.

- component:

  Submodel to extract: `"survival"` (default, log-hazard ratios),
  `"longitudinal"` (biomarker trajectory slopes), or `"all"` (full joint
  parameter vector).

- risk:

  Competing-risk index (default `1L`).

- biomarker:

  Longitudinal biomarker index or name (default `1L`).

- ...:

  Further arguments.

- type:

  For [`vcov()`](https://rdrr.io/r/stats/vcov.html): `"sandwich"`
  (default, patient-clustered Huber–White) or `"observed"` (Louis
  observed Fisher). For
  [`predict()`](https://rdrr.io/r/stats/predict.html): `"response"`
  (relative hazard / biomarker mean) or `"link"` (linear predictor).

- newdata:

  Optional data frame for
  [`predict()`](https://rdrr.io/r/stats/predict.html).
