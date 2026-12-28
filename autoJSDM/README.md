# autoJSDM — Fast Generalised & Opportunistic Joint Species Distribution Modelling

**autoJSDM** is a lean, multithreaded R/C++17 OpenMP package for frequentist penalised-likelihood **Joint Species Distribution Modelling (JSDM)** with **automatic latent-dimension selection** and **calibrated frequentist inference**. It unifies two major workflows under one fast computational engine:

1. **Standard (perfect-detection) JSDMs (`jsdm()`):** Presence-absence (Bernoulli-logit), count (Poisson-log, Negative Binomial NB2-log), continuous (Gaussian), and positive (Gamma-log) metacommunities with native `NA` missing-value handling, environmental covariates, fourth-corner species traits, phylogenetic partial pooling (REML Pagel's $\rho$), and B-spline projected spatial GP latent factors.
2. **Opportunistic Spatiotemporal Site-Occupancy JSDMs (`occ_jsdm()`):** Designed for massive citizen-science checklist portals (GBIF, iNaturalist, eBird, Waarnemingen.be / Observation.org), jointly disentangling **imperfect detection**, **cyclic seasonal phenology**, **observer-species reporting biases**, **environmental & trait-phylogeny niches**, **smooth interannual trends**, and **spatial/spatiotemporal residual co-occurrence**—in **minutes on a laptop** rather than **days on an HPC cluster**.

## Why autoJSDM?

| Capability | Bayesian HMC / Stan (e.g. Fajgenblat et al. 2025) | Naive Presence-Absence JSDM | **autoJSDM (C++17 OpenMP)** |
| :--- | :--- | :--- | :--- |
| **Flanders Odonata (112.6k visits × 50 spp × 15 yrs)** | **7 days on 36 HPC cores** (6,048 CPU-h) | Seconds (severely biased) | **4.9 min on 4 threads** (0.32 CPU-h; **~18,600× less CPU**) |
| **Extrapolation to all 93,135 Flanders waterbodies** | Post-hoc MCMC draws | Biased occupancy & trends | **11.5 s** (69.9M site-year-species predictions) |
| **Empirical 95% frequentist CI coverage** | Prior-dependent; not calibrated | **68.4%** (severe under-coverage) | **95.3%–95.6%** (Louis + site-clustered sandwich) |
| **Interannual trend bias under rising survey effort** | Unbiased (at massive cost) | **+0.197 logit/yr** (spurious increases) | **-0.004 logit/yr** (virtually unbiased) |
| **Latent factor dimension choice** | Fixed a priori (`N_dims`) or slow WAIC/LOO | Fixed a priori or slow CV | **Automatic** Fisher-calibrated rank (`prediction`/`support`/`bic`) |
| **Finite-sample post-selection validation** | Posterior predictive checks only | None | **Exact Universal Inference** (`validate_jsdm()`, FWER & e-BH FDR) |

---

## Highlight 1: Flanders Odonata Citizen-Science Metacommunity (112,576 Visits, 93,135 Waterbodies)

Applied to the public Flanders dragonfly & damselfly checklist archive from Fajgenblat et al. (2025, *Ecology Letters*, 467,126 sightings filtered to 112,576 checklists across 6,092 standing waterbodies, 50 species, 15 years [2009–2023], and 441 observers), `occ_jsdm()` fits the full spatiotemporal site-occupancy JSDM in **292.0 s** (4 OpenMP threads), automatically selecting **10 spatial GP latent factors** (93.5% spatial signal) and **5 observer detection factors**, and confirming all **18/18 model blocks & latent axes** on held-out 20% validation visits at exact finite-sample $\text{FWER} \le 0.05$.

### Disentangling Seasonal Phenology & Observer Skill / Preference Bias

![Flanders Odonata seasonal phenology and observer detection ordination](man/figures/fig2_flanders_detection.png)

### Environmental Associations, Fourth-Corner Traits & Residual Co-Occurrence

`autoJSDM` recovers 213/600 significant environmental associations (95% Louis + site-clustered sandwich CIs), 19 significant fourth-corner trait–environment interactions (e.g., warm-adapted thermal index STI positively linked to coastal habitats $+1.02$, $p = 8.1 \times 10^{-6}$, and brownfields $+0.66$, $p = 0.011$; nutrient preference positively linked to alluvial forests $+0.70$ and negatively to oligotrophic coastal habitats $-0.77$; permanent-pond specialists positively linked to pond area $+0.37$, $p = 3.6 \times 10^{-5}$), and crisp ecological guild structure in residual co-occurrence.

![Flanders Odonata environmental associations and residual co-occurrence matrix](man/figures/fig3_flanders_community.png)

### 15-Year Occupancy Trajectories & 93,135-Waterbody Richness Maps (11.5 s)

Extrapolating the fitted occupancy model across **all 93,135 standing waterbodies in Flanders** over all 15 years takes **11.5 seconds**, clearly recovering the iconic high-richness Campine hotspot (northeastern Flanders, >22 species) alongside warm-adapted Mediterranean range expansions (*Leucorrhinia caudalis*, *Sympetrum meridionale*, *Aeshna affinis*, *Anax parthenope*, *Coenagrion scitulum*) and steep declines of cold-adapted oligotrophic bog/heathland specialists (*Sympetrum danae*, *Pyrrhosoma nymphula*, *Leucorrhinia rubicunda*, *Aeshna juncea*).

![Flanders Odonata 15-year occupancy trends and 93,135-waterbody richness maps](man/figures/fig4_flanders_trends_maps.png)

---

## Highlight 2: Calibrated 95% Frequentist Coverage, Bias Removal & Automatic Rank Recovery

Across 20 Monte Carlo replicates (simulation benchmark `benchmarks/01_coverage_and_bias.R`), `autoJSDM` achieves nominal **95.3%** (standard JSDM sandwich), **95.6%** (occupancy slopes, Louis + site-clustered sandwich), and **93.6%** (detection slopes) frequentist 95% CI coverage—whereas naive presence-absence JSDMs collapse to **68.4%** coverage and fabricate spurious **+0.197** positive annual trends when volunteer survey effort grows over time. Under the null ($k = 0$), automatic Fisher rank selection selects **0.00/20** false spatial or observer factors; under signal ($k = 2$), it recovers mean rank **1.95** (spatial) and **2.00** (observer) with residual association correlation $r = 0.89$, while split-sample Universal Inference achieves **0.0% empirical null FWER** and **100% confirmation power**.

![autoJSDM frequentist coverage, bias removal, rank recovery, and universal inference benchmarks](man/figures/fig1_simulation_benchmarks.png)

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

# Simulate a 120-site x 25-species community with traits, phylogeny, and 2 spatial latent factors
sim <- sim_jsdm(n_sites = 120, n_species = 25, k_latent = 2, family = "binomial", seed = 1)

fit <- jsdm(
  Y = sim$Y, X = sim$X, family = "binomial",   # also: "poisson", "nb", "gaussian", "gamma"
  traits = sim$traits, phylo = sim$phylo, coords = sim$coords,
  ic = "prediction", max_rank = 6, ncores = 4
)
print(fit)
summary(fit)

# Calibrated 95% frequentist confidence intervals (Huber-White sandwich)
head(confint(fit, parm = "occupancy", level = 0.95))
confint(fit, parm = "traits", level = 0.95)

# Publication-ready ggplot2 visualisations
plot(fit, type = "associations")
plot(fit, type = "effects")
plot(fit, type = "traits")
```

### 2. Opportunistic Spatiotemporal Site-Occupancy JSDM + Universal Inference

```r
library(autoJSDM)

sim <- sim_opportunistic_jsdm(
  n_sites = 120, n_years = 6, n_species = 20,
  n_observers = 30, n_visits = 2400, k_latent = 2, k_obs = 2, seed = 42
)

# Hold out 25% of visits for exact finite-sample Universal Inference confirmation
idx_tr <- sample.int(nrow(sim$Y), floor(0.75 * nrow(sim$Y)))
idx_va <- setdiff(seq_len(nrow(sim$Y)), idx_tr)

dat_tr <- prep_opportunistic_data(
  sim$Y[idx_tr, ], site = sim$visit_meta$site[idx_tr], year = sim$visit_meta$year[idx_tr],
  week = sim$visit_meta$week[idx_tr], observer = sim$visit_meta$observer[idx_tr],
  X_occ = sim$X_occ, X_det = sim$X_det[idx_tr, , drop = FALSE],
  traits = sim$traits, phylo = sim$phylo, coords = sim$coords,
  n_sites = sim$n_sites, n_years = sim$n_years, n_weeks = 52, n_observers = sim$n_observers
)
dat_va <- prep_opportunistic_data(
  sim$Y[idx_va, ], site = sim$visit_meta$site[idx_va], year = sim$visit_meta$year[idx_va],
  week = sim$visit_meta$week[idx_va], observer = sim$visit_meta$observer[idx_va],
  X_occ = sim$X_occ, X_det = sim$X_det[idx_va, , drop = FALSE],
  coords = sim$coords, n_sites = sim$n_sites, n_years = sim$n_years,
  n_weeks = 52, n_observers = sim$n_observers
)

fit <- occ_jsdm(dat_tr, max_rank = 6, max_obs_rank = 4, ncores = 4)
print(fit)

# Exact finite-sample split-sample Universal Inference (FWER <= 0.05)
validate_jsdm(fit, dat_va, alpha = 0.05, control = "FWER")

# Out-of-sample species richness & 15-year change predictions
rich <- predict_richness(fit, X_new = sim$X_occ, coords_new = sim$coords)
plot(fit, type = "phenology")
plot(fit, type = "observer")
plot(fit, type = "trends")
```

---

## Companion Packages in the Unified Frequentist Suite

| Package | Problem Domain | Core Criterion & Inference |
| :--- | :--- | :--- |
| [**autoGMF**](https://tomwenseleers.github.io/autoGMF/) | Unsupervised generalised matrix factorisation (PCA, GLM-PCA, Bregman NMF) | Fisher-calibrated automatic rank + Universal Inference |
| [**autoGTF**](https://tomwenseleers.github.io/autoGTF/) | Generalised multi-way tensor factorisation (CP, Tucker, NTF, shape constraints) | Injective-norm automatic rank + Universal Inference |
| [**autoGRRR**](https://tomwenseleers.github.io/autoGRRR/) | Supervised GLM reduced-rank regression & generalised redundancy analysis | Fisher-calibrated automatic rank + Universal Inference |
| [**autoSelect**](https://tomwenseleers.github.io/autoSelect/) | Best subset & group selection for GLMs, GLS, GEE, and GWAS | Penalised deviance + FWER/FDR & selective inference |
| [**autoCluster**](https://tomwenseleers.github.io/autoCluster/) | Exponential-family mixture clustering, sparse Bregman X-e-means & admixture | Automatic $K$ selection + Universal & thinning inference |
| [**autoJSDM**](https://tomwenseleers.github.io/autoJSDM/) | Standard & opportunistic spatiotemporal site-occupancy JSDMs | Automatic spatial/observer ranks + Louis/sandwich CIs & Universal Inference |

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
