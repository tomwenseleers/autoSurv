# autoSurv 0.2.0

* Initial release of `autoSurv`: compiled C++17 OpenMP multivariate joint
  longitudinal-survival and competing-risks models with exact Gaussian-conjugate
  adaptive 2-D Gauss-Hermite quadrature (49 tensor nodes), analytical
  Fisher-identity gradients, Fellner-Schall REML piecewise-exponential baseline
  hazard smoothing, subject-clustered Huber-White sandwich confidence intervals,
  exact posterior-averaged landmark dynamic survival prediction (`dynamic_predict()`
  and `time_auc()`), and strictly patient-disjoint Universal Inference / paired
  predictive validation (`validate_surv()`).
