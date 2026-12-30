# Six-Package Clinical Benchmarks, Quadrature Ablation & 10,000-Patient EHR Scaling

All results below are reproducible via
`benchmarks/01_simulation_benchmarks.R`,
`benchmarks/02_pbc_and_ehr10k.R`, and
`benchmarks/03_competitor_benchmarks.R`.

## 1. Six-Package Mayo Clinic PBC Concordance, Quadrature Ablation & Dynamic Calibration

- **1-Biomarker PBC (`log_bili -> death/transplant`, $`N=312`$, 1,807
  visits):** `autoSurv` recovers $`\hat{\alpha} = 1.375`$ (SE `0.1092`)
  in **0.31 s**, matching `JM` (`1.369`, `11.13 s`, **35.9x slower**),
  `JMbayes2` MCMC (`1.379`, `27.03 s`, **87.2x slower**), and `joineRML`
  MCEM (`1.355`, `53.30 s`, **171.9x slower**).
- **3-Biomarker & 5-Biomarker PBC:** 3-biomarker `autoSurv` runs in
  **2.22 s** vs. **37.97 s** for `JMbayes2` (**17.1x speedup**), while
  5-biomarker `autoSurv` with native visit-level `NA` runs in **2.61 s**
  ($`\hat{\alpha} = 1.527`$) without dropping incomplete clinic rows.
- **Quadrature accuracy ablation ($`n_i = 15`$ visits/patient):** As
  residual measurement noise shrinks from $`\sigma = 0.80`$ to $`0.10`$,
  fixed-grid $`7\times 7`$ GH absolute log-likelihood error explodes
  from `2.74` to `200.7` nats, whereas `autoSurv`’s exact conjugate
  adaptive $`7\times 7`$ GH stays below `1.5e-9` at $`\sigma=0.80`$ and
  below `5e-15` nats at $`\sigma \le 0.20`$.

![Six-package concordance, quadrature ablation, and dynamic
calibration](figures/fig4_competitor_and_calibration.png)

Six-package concordance, quadrature ablation, and dynamic calibration

## 2. Adversarial Informative-Dropout & Competing-Risks Coverage

Under informative dropout ($`\alpha = 0.90`$, $`\sigma = 0.65`$,
$`N = 400`$, 25 reps), naive LOCF Cox attenuates
$`\hat{\alpha} = 0.693`$ and collapses to **8.0%** 95% CI coverage,
whereas `autoSurv` recovers $`\hat{\alpha} = 0.911`$ with **96.0%**
observed / **92.0%** sandwich coverage in **0.34 s**. On 4-biomarker
competing-risks cohorts with 15% missingness ($`N = 500`$, 20/20
converged), empirical coverage is exact **95.0%** on both causes, and
100-replicate patient-disjoint Conditional UI incurs **0/100 (0.0%)**
null false positives with **100%** signal power.

![Adversarial joint model simulation
benchmarks](figures/fig1_surv_simulation.png)

Adversarial joint model simulation benchmarks

## 3. Competing-Risks Mayo Clinic PBC & 10,000-Patient Biobank EHR Cohort

- **Mayo Clinic PBC (3 biomarkers, competing death vs. transplant, 5.4
  s):** Opposing age effects for death ($`+0.662`$,
  $`p = 1.6 \times 10^{-8}`$) vs. transplant ($`-0.600`$,
  $`p = 3.1 \times 10^{-4}`$); 5-fold CV dynamic AUROC **0.9126** (year
  2-\>4) and **0.8744** (year 5-\>7, vs. **0.6652** baseline Cox);
  disjoint 156-patient Conditional UI **$`\log e = +46.9`$**.
- **10,000-Patient x 5-Biomarker EHR Cohort (51,741 visits):** Converges
  in **24.52 s** on 4 threads (3.9x speedup over 96.45 s on 1 thread)
  and **26.50 s** on 8 threads with full observed Hessian and sandwich
  covariance, dynamically scoring 2,000 held-out patients in **0.020 s**
  (AUROC **0.8006**).

![Mayo Clinic PBC 3-biomarker competing-risks
analysis](figures/fig2_pbc_clinical.png)![10,000-patient EHR OpenMP
scaling and exact recovery](figures/fig3_ehr10k_scaling.png)
