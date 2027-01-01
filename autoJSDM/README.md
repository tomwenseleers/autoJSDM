# autoJSDM — Fast Generalised & Opportunistic Joint Species Distribution Modelling

**autoJSDM** (v0.2.0) is a lean, multithreaded R/C++17 OpenMP package for frequentist penalised-likelihood **Joint Species Distribution Modelling (JSDM)** with **automatic latent-dimension selection** and **calibrated frequentist inference**. It unifies two major workflows under one fast computational engine:

1. **Standard (perfect-detection) JSDMs (`jsdm()`):** Presence-absence (Bernoulli-logit), count (Poisson-log, Negative Binomial NB2-log), continuous (Gaussian), and positive (Gamma-log) metacommunities with native `NA` missing-value handling, environmental covariates, fourth-corner species traits, PQL de-shrunk REML phylogenetic meta-regression (Pagel's $\rho$), B-spline projected spatial GP latent factors, and spatial-confounding Schur-complement sandwich CIs.
2. **Opportunistic Spatiotemporal Site-Occupancy JSDMs (`occ_jsdm()`):** Built for massive citizen-science checklist portals (GBIF, iNaturalist, eBird, Waarnemingen.be / Observation.org), integrating out both site–year latent presence $z_{u,j}$ (analytically) and **persistent species-specific waterbody random effects** $r_{s,j} \sim \mathcal{N}(0, \sigma_{w,j}^2)$ via **exact 9-point Gauss–Hermite quadrature**, optimised to tight convergence via **compiled C++17 OpenMP L-BFGS** with **REML spatial smoothness** estimation, cyclic seasonal phenology, observer–species detection axes, smooth interannual trends, and site-split validation.

## Why autoJSDM?

| Capability | Bayesian HMC / Stan (Fajgenblat et al. 2025) | Naive Presence-Absence JSDM | **autoJSDM v0.2.0 (C++17 OpenMP)** |
| :--- | :--- | :--- | :--- |
| **Flanders Odonata (112.6k visits × 50 spp × 15 yrs)** | **7 days on 36 HPC cores** (6,048 CPU-h; ~3 days warm-started laptop HMC) | Seconds (severely biased) | **8.2 min on 8 threads** (1.09 CPU-h, fully converged, 14 sp + 17 obs + GH waterbody REs) |
| **Extrapolation to all 93,135 Flanders waterbodies** | Post-hoc MCMC draws | Biased occupancy & trends | **43.4 s** (69.9M GH-marginalized predictions) |
| **Empirical 95% coverage (LVs + confounding + low det)** | Prior-dependent; not guaranteed | **46.1%** (severe under-coverage) | **93.6%–96.2%** (GH + Louis + spatial-Schur + Kass–Steffey) |
| **Trend slope 95% coverage (exact Fisher/sandwich)** | Posterior draws | Severely biased under effort boom | **95.0%** (exact joint `(Intercept, B_time)` covariance) |
| **Latent factor dimension choice** | Fixed *a priori* (`10, 5, 5`) | Fixed *a priori* or slow CV | **Automatic** REML-edf Fisher-calibrated rank (stopped naturally at `14` & `17`) |
| **Site-split out-of-sample & Universal Inference** | Posterior predictive checks only | None | **Site-split `validate_jsdm()`** (0/100 `val_refit` & 1/100 `train_refit` null FP) |

---

## Highlight 1: Converged Flanders Odonata Case Study (112,576 Checklists, 93,135 Waterbodies)

Applied to the publicly released **desensitized** Flanders dragonfly & damselfly checklist archive from Fajgenblat et al. (2025, *Ecology Letters*; week-aggregated `linked_sightings_desensitized.csv`, 467,126 sightings filtered identically to 112,576 checklists across 6,092 standing waterbodies, 50 species, 15 years [2009–2023], and 441 observers), `occ_jsdm()` converges cleanly in **490.1 s (8.2 min on 8 laptop threads; 1.09 CPU-hours)** (`342` L-BFGS iterations, `final delta_ll = 0.12`, exact marginalized log-likelihood `-588,147.2`), automatically stopping without hitting rank caps at **14 REML spatial GP axes** (14×14 ~20 km grid, $\lambda_{\text{sp}} \in [0.038, 0.302]$, $\text{edf} \in [20.6, 52.3]$) and **17 observer detection axes**, with substantial persistent waterbody heterogeneity (median $\hat{\sigma}_w = 2.24$, mean spatial signal $= 39.7\%$) and REML phylogenetic signal $\hat{\rho}_{\text{occ}} = 10.8\%$ (closely matching the 11.3% posterior median in Fajgenblat et al. 2025). On an **80/20 site-level split** (1,219 completely disjoint validation waterbodies), paired predictive validation (`null_mode = "train_refit"`) confirms all **5/5 model blocks** simultaneously at `FWER <= 0.05` (with exact composite-null `val_refit` Universal Inference also confirming phenology and observer factors).

### Disentangling Seasonal Phenology & Observer Skill / Preference Bias

![Flanders Odonata seasonal phenology and observer detection ordination](man/figures/fig2_flanders_detection.png)

### Environmental Associations, Fourth-Corner Traits & Residual Co-Occurrence

With exact GH waterbody marginalization, spatial-confounding Schur complements, and unbiased REML meta-regression, `autoJSDM` identifies **179/600** significant species–environment associations and **11 robust fourth-corner trait–environment interactions** (e.g., permanent-pond preference positively linked to waterbody area $+0.644, p = 4.6 \times 10^{-4}$ and wetlands $+0.567$, and negatively linked to temporary deciduous-forest pools $-0.475$ and heathland pools $-0.486$; nutrient level positively linked to wetlands $+1.171, p = 0.0019$ and alluvial forests $+1.004, p = 0.0081$; Species Thermal Index positively linked to warm brownfields $+0.827, p = 0.050$). Across the 14 spatial GP axes, residual co-occurrence sharply resolves the bog/heathland specialist guild (*Coenagrion hastulatum*, *Somatochlora arctica*, *Leucorrhinia dubia*, *L. rubicunda*, *Aeshna juncea*, *Sympetrum danae*), early-successional pioneers, and large eutrophic waterbody guilds.

![Flanders Odonata environmental associations and residual co-occurrence matrix](man/figures/fig3_flanders_community.png)

### 15-Year Occupancy Trajectories & 93,135-Waterbody Richness Maps (43.4 s)

Exact Fisher/sandwich trend inference identifies **18 significantly increasing** warm-adapted expanders (*Aeshna isoceles*, *Coenagrion scitulum*, *Sympetrum meridionale*, *Lestes virens*, *Anax parthenope*, *Leucorrhinia caudalis*) and **23 significantly declining** taxa led by cold-adapted oligotrophic specialists (*Sympetrum danae*, *Leucorrhinia rubicunda*, *Sympetrum depressiusculum*, *Aeshna juncea*, *Pyrrhosoma nymphula*), with trend standard errors scaling properly with detection counts ($r(\text{SE}, 1/\sqrt{\text{detections}}) = 0.721$; e.g., rare *Somatochlora arctica* SE $= 0.049$ vs. ubiquitous *Orthetrum cancellatum* SE $= 0.015$). GH-marginalized extrapolation across **all 93,135 standing waterbodies in Flanders** over 15 years takes **43.4 s**, recovering the iconic Campine richness hotspot (mean 18.6 species in NE Flanders vs. 15.0 overall).

![Flanders Odonata 15-year occupancy trends and 93,135-waterbody richness maps](man/figures/fig4_flanders_trends_maps.png)

---

## Highlight 2: Adversarial 95% Coverage Stress Tests & 100-Replicate Composite-Null Validation

Across 20 Monte Carlo replicates with active latent factors ($k_{\text{sp}}=2, k_{\text{obs}}=2$), persistent waterbody REs ($\sigma_w = 0.7$), spatial confounding (`0.6`), and Odonata-level low detection (`-1.8` logit, ~14%), `autoJSDM` achieves near-nominal 95% frequentist coverage across every regime (**97.6%** standard JSDM $k=2$ + confounding, **93.6%** occupancy + LVs + RE, **93.7%** + spatial confounding, **96.2%** + low detection, **93.6%** detection slopes, **95.0%** exact Fisher/sandwich trend slopes, and **94.2%** fourth-corner traits $G$)—versus **46.1%** for naive presence-absence JSDMs. Automatic rank selection yields **0.00/0.00** false factors under the null (even with $\sigma_w = 0.7$) and **2.00/2** exact spatial recovery under low detection ($r(\hat{R}_{\text{sp}}, R^*) = 0.888$). In a **100-replicate composite-null stress test** (`zero_env = TRUE` with active LVs, spatial confounding, and waterbody REs) on site-level splits, false-confirmation rates are **0/100 (0.0%)** under exact `val_refit` Universal Inference and **1/100 (1.0%)** under paired `train_refit` predictive validation (target $\le 5\%$).

![autoJSDM adversarial frequentist coverage, bias removal, rank recovery, and composite-null validation benchmarks](man/figures/fig1_simulation_benchmarks.png)

---

## Installation

```r
# Install from GitHub (requires a C++17 compiler; OpenMP used automatically if available)
remotes::install_github("tomwenseleers/autoJSDM", subdir = "autoJSDM")
```

## Quick Start

### 1. Standard Multi-Family JSDM (with Traits, Phylogeny, Spatial GP & Native `NA`s)

```r
library(autoJSDM)

sim <- sim_jsdm(n_sites = 120, n_species = 25, k_latent = 2,
                spatial_cov_corr = 0.5, family = "binomial", seed = 1)

fit <- jsdm(
  Y = sim$Y, X = sim$X, family = "binomial",   # also: "poisson", "nb", "gaussian", "gamma"
  traits = sim$traits, phylo = sim$phylo, coords = sim$coords,
  ic = "prediction", max_rank = 6, ncores = 4
)
print(fit)
summary(fit)

# Calibrated 95% frequentist CIs (spatial-Schur + Kass-Steffey + Huber-White sandwich)
head(confint(fit, parm = "occupancy", level = 0.95))
confint(fit, parm = "traits", level = 0.95)

# Native emmeans, marginaleffects, effects & DHARMa interoperability
# emmeans::emmeans(fit, ~ env1, at = list(env1 = c(-1, 1)), species = 1L, type = "response")
# plot(effects::allEffects(fit)); marginaleffects::avg_slopes(fit, variables = "env1")
```

### 2. Opportunistic Spatiotemporal Site-Occupancy JSDM + Site-Split Validation

```r
library(autoJSDM)

sim <- sim_opportunistic_jsdm(
  n_sites = 120, n_years = 6, n_species = 20,
  n_observers = 30, n_visits = 2600,
  k_latent = 2, k_obs = 2, site_re_sd = 0.7, seed = 42
)

dat <- prep_opportunistic_data(
  sim$Y, site = sim$visit_meta$site, year = sim$visit_meta$year,
  week = sim$visit_meta$week, observer = sim$visit_meta$observer,
  X_occ = sim$X_occ, X_det = sim$X_det,
  traits = sim$traits, phylo = sim$phylo, coords = sim$coords
)

# Split strictly by independent sites/waterbodies (required for occupancy hypotheses)
sp <- split_opportunistic_data(dat, frac_train = 0.75, by = "site", seed = 43)

fit <- occ_jsdm(sp$train, site_re = TRUE, use_lbfgs = TRUE,
                max_rank = 6, max_obs_rank = 6, ncores = 4)
print(fit)

# Site-split paired predictive validation (train_refit) & exact Universal Inference (refit)
validate_jsdm(fit, sp$val, train_data = sp$train, null_mode = "train_refit", control = "FWER")
validate_jsdm(fit, sp$val, null_mode = "refit", control = "FWER")

# Calibrated trend CIs & GH-marginalized richness extrapolation
head(confint(fit, parm = "trends"))
rich <- predict_richness(fit, X_new = sim$X_occ, coords_new = sim$coords)
plot(fit, type = "phenology"); plot(fit, type = "trends")
```

---

## Companion Packages in the Unified Frequentist Suite

| Package | Problem Domain | Core Criterion & Inference |
| :--- | :--- | :--- |
| [**autoGMF**](https://tomwenseleers.github.io/autoGMF/) | Unsupervised generalised matrix factorisation (PCA, GLM-PCA, Bregman NMF) | Fisher-calibrated automatic rank + Universal Inference |
| [**autoGTF**](https://tomwenseleers.github.io/autoGTF/) | Generalised multi-way tensor factorisation (CP, Tucker, NTF, shape constraints) | Injective-norm automatic rank + Universal Inference |
| [**autoGRRR**](https://tomwenseleers.github.io/autoGRRR/) | Supervised GLM reduced-rank regression & generalised redundancy analysis | Fisher-calibrated automatic rank + Universal Inference |
| [**autoGLM**](https://tomwenseleers.github.io/autoGLM/) | Best subset & group selection for GLMs, GLMMs, GLS, GEE, and GWAS | Penalised deviance + FWER/FDR & selective inference |
| [**autoCluster**](https://tomwenseleers.github.io/autoCluster/) | Exponential-family mixture clustering, sparse Bregman X-e-means & admixture | Automatic $K$ selection + Universal & thinning inference |
| [**autoJSDM**](https://tomwenseleers.github.io/autoJSDM/) | Standard & opportunistic spatiotemporal site-occupancy JSDMs | GH waterbody REs + L-BFGS + Schur/Louis CIs & site-split validation |

## Citation

To cite **autoJSDM** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoJSDM")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoJSDM/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoJSDM: Fast Generalised and Opportunistic Joint Species Distribution Modelling*. R package version 0.2.0, <https://tomwenseleers.github.io/autoJSDM/>.

```bibtex
@Manual{autojsdm_pkg,
  title  = {autoJSDM: Fast Generalised and Opportunistic Joint Species Distribution Modelling},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.2.0},
  url    = {https://tomwenseleers.github.io/autoJSDM/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoJSDM: Fast Frequentist Generalised and Opportunistic Joint Species Distribution Modelling*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoJSDM/blob/main/autoJSDM-paper/autoJSDM.pdf>.

```bibtex
@Misc{autojsdm_paper,
  title        = {autoJSDM: Fast Frequentist Generalised and Opportunistic Joint Species Distribution Modelling},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoJSDM/blob/main/autoJSDM-paper/autoJSDM.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.