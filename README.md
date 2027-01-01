# autoSurv: Fast Multivariate Joint Longitudinal--Survival and Competing-Risks Models

**`autoSurv`** (v0.2.0) is a multithreaded R/C++17 OpenMP package for fast, frequentist multivariate joint longitudinal--survival and competing-risks modelling. It eliminates the multi-hour MCMC bottlenecks of Bayesian joint modelling (`JMbayes2`, `rstanarm`) and MCEM overhead of `joineRML` while avoiding the severe measurement-error attenuation and informative-dropout bias of naive time-varying Cox models.

* **Documentation & Vignettes:** https://tomwenseleers.github.io/autoSurv/
* **GitHub Repository:** https://github.com/tomwenseleers/autoSurv
* **Preliminary manuscript draft (potential target journal: *Biostatistics*, 19 pp.):** [autoSurv.pdf](autoSurv-paper/autoSurv.pdf)

## Key Methodological Features

1. **Exact Gaussian-Conjugate Adaptive 2-D Gauss--Hermite Quadrature:** Centres 49 tensor Gauss--Hermite nodes dynamically on each patient's exact closed-form bivariate normal longitudinal posterior $\mathcal{N}(\hat{\mathbf{b}}_i^{\text{long}}, \hat{\mathbf{V}}_i^{\text{long}})$, achieving $<5\times 10^{-15}$ log-likelihood accuracy regardless of visit density or measurement noise (where fixed $7\times 7$ GH errs by $>200$ nats).
2. **Exact Closed-Form Piecewise-Exponential Cumulative Hazard & Louis Fisher-Identity Gradients:** Integrates $\int_a^b \exp(c_0 + c_1 t)\,dt$ analytically inside every interval and evaluates exact marginal gradients in compiled C++17 OpenMP L-BFGS with automatic **Fellner--Schall REML** baseline-hazard smoothing.
3. **Multivariate Biomarkers & Competing Risks with Native Visit-Level Missingness:** Jointly links $M \ge 1$ longitudinal biomarkers (with entry-level `NA` skipped natively) to $K \ge 1$ competing time-to-event outcomes under `"current_value"` or `"shared_re"` (plus optional slope) associations.
4. **Calibrated Inference & Dynamic Landmark Prediction:** Exact observed marginal Hessian and patient-clustered Huber--White sandwich 95% CIs (`confint()`), millisecond posterior-averaged dynamic survival curves (`dynamic_predict()`, `time_auc()`), and strictly patient-disjoint **Conditional Survival Universal Inference** (`split_surv_data()`, `validate_surv()`).

## Installation

```r
remotes::install_github("tomwenseleers/autoSurv", subdir = "autoSurv")
```

## Six-Package Head-to-Head Mayo Clinic PBC Benchmark ($N=312$, 1,807 Visits)

| Clinical Regime | Method | Wall Time (s) | Speedup | $\hat{\alpha}$ (SE) |
|---|---|---:|---:|---:|
| **PBC 1-Biomarker** (`log_bili`) | **`autoSurv` (Conjugate aGH)** | **0.31** | **1.0x** | **1.375 (0.1092)** |
| PBC 1-Biomarker | `JM` (pseudo-aGH) | 11.13 | 35.9x slower | 1.369 (0.1001) |
| PBC 1-Biomarker | `JMbayes2` (MCMC 3x3.5k) | 27.03 | 87.2x slower | 1.379 (0.0975) |
| PBC 1-Biomarker | `joineRML` (MCEM) | 53.30 | 171.9x slower | 1.355 (0.0800) |
| PBC 1-Biomarker | Two-Stage `lme4` + Cox | 0.27 | 0.9x | 1.406 (0.0931) |
| PBC 1-Biomarker | Naive LOCF Cox | <0.01 | -- | 1.492 (0.0961) |
| **PBC 3-Biomarker** (`bili, alb, PT`) | **`autoSurv` vs. `JMbayes2`** | **2.22 vs. 37.97** | **17.1x faster** | Native visit `NA` |
| **PBC 5-Biomarker** (+ `alk, AST`) | **`autoSurv` (native visit `NA`)** | **2.61** | -- | **1.527** (0 dropped rows) |

![Six-package Mayo Clinic PBC concordance, quadrature ablation, and dynamic calibration](autoSurv/man/figures/fig4_competitor_and_calibration.png)

## Flagship Highlights

### 1. Eliminating Informative-Dropout & Attenuation Bias (Adversarial Simulation)

Across 25 replicates ($N = 400$, $\alpha = 0.90$, $\sigma = 0.65$), naive LOCF Cox suffers catastrophic attenuation ($\hat{\alpha} = 0.693$, **8.0%** 95% CI coverage). `autoSurv` recovers $\hat{\alpha} = 0.911$ (**96.0%** observed / **92.0%** sandwich coverage) in **0.34 s**. On 4-biomarker competing-risks cohorts with 15% missingness ($N = 500$, 20/20 converged), empirical coverage is **95.0%** on both risks, while 100-replicate patient-disjoint null validation incurs **0/100 (0.0%)** false confirmations (`val_refit` exact Conditional UI) and **1/100 (1.0%)** (`train_refit`) with **100%** signal power.

![Adversarial joint longitudinal-survival simulation benchmark](autoSurv/man/figures/fig1_surv_simulation.png)

### 2. Competing-Risks Mayo Clinic PBC & 10,000-Patient Biobank EHR Cohort

On Mayo Clinic PBC (3 biomarkers, competing death vs. transplant, **5.4 s**), `autoSurv` uncovers opposing age effects for death ($+0.662$, $p = 1.6 \times 10^{-8}$) vs. transplant ($-0.600$, $p = 3.1 \times 10^{-4}$), 5-fold CV dynamic **AUROC = 0.913** (year 2->4) and **0.874** (year 5->7, vs. **0.665** baseline Cox), and disjoint 156-patient confirmation **$\log e = +46.9$**. On a **10,000-patient x 5-biomarker EHR cohort** (51,741 visits), `autoSurv` converges in **24.5 s (4 threads)** / **26.5 s (8 threads with full Hessian & sandwich CIs)** and dynamically scores 2,000 held-out patients in **0.020 s** (AUROC **0.801**).

![Mayo Clinic PBC 3-biomarker competing-risks analysis and dynamic AUROC](autoSurv/man/figures/fig2_pbc_clinical.png)
![10,000-patient EHR OpenMP scaling and parameter recovery](autoSurv/man/figures/fig3_ehr10k_scaling.png)

## Quick Start

```r
library(autoSurv)

sim <- sim_joint_surv(N = 300, M = 3, K_risk = 2, alpha_val = c(0.85, -0.55), seed = 1)
fit <- joint_surv(
  long_data = sim$long_data, surv_data = sim$surv_data,
  biomarkers = c("y1", "y2", "y3"),
  long_covariates = "trt", surv_covariates = "trt", ncores = 4
)
confint(fit, se_type = "sandwich")
pred <- dynamic_predict(fit, sim$long_data, sim$surv_data, t_land = 2.0, t_hor = 5.0)

# Native emmeans, marginaleffects, effects & broom interoperability (survival or longitudinal submodel)
# emmeans::emmeans(fit, ~ trt, at = list(trt = c(-0.5, 0.5)), component = "survival")
# plot(effects::allEffects(fit)); marginaleffects::avg_comparisons(fit, variables = "trt")
```

## Citation

To cite **autoSurv** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoSurv")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoSurv/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoSurv: Fast Multivariate Joint Longitudinal-Survival and Competing-Risks Models*. R package version 0.2.0, <https://tomwenseleers.github.io/autoSurv/>.

```bibtex
@Manual{autosurv_pkg,
  title  = {autoSurv: Fast Multivariate Joint Longitudinal-Survival and Competing-Risks Models},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.2.0},
  url    = {https://tomwenseleers.github.io/autoSurv/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoSurv: Fast Multivariate Joint Longitudinal-Survival and Competing-Risks Modelling*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoSurv/blob/main/autoSurv-paper/autoSurv.pdf>.

```bibtex
@Misc{autosurv_paper,
  title        = {autoSurv: Fast Multivariate Joint Longitudinal-Survival and Competing-Risks Modelling},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoSurv/blob/main/autoSurv-paper/autoSurv.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation and manuscript. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.