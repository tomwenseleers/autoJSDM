# autoJSDM — Fast Generalised & Opportunistic Joint Species Distribution Modelling

[![Documentation](https://img.shields.io/badge/docs-pkgdown-00798c)](https://tomwenseleers.github.io/autoJSDM/)

**autoJSDM** (v0.2.0) is a fast, multithreaded R/C++17 OpenMP framework for frequentist penalised-likelihood **Joint Species Distribution Modelling (JSDM)** with **automatic latent-dimension selection** and **calibrated frequentist inference**. It unifies:

- **Standard (perfect-detection) JSDMs (`jsdm()`):** Bernoulli-logit, Poisson-log, Negative Binomial (NB2), Gaussian, and Gamma responses with native `NA` handling, environmental covariates, fourth-corner species traits, PQL de-shrunk REML phylogenetic meta-regression (Pagel's $\rho$), B-spline projected spatial GP latent factors, and spatial-confounding Schur-complement sandwich confidence intervals.
- **Opportunistic Spatiotemporal Site-Occupancy JSDMs (`occ_jsdm()`):** Built for massive citizen-science checklist archives (GBIF, iNaturalist, eBird, Waarnemingen.be), integrating out latent site–year presence $z_{u,j}$ analytically and **persistent species-specific waterbody random effects** $r_{s,j} \sim \mathcal{N}(0, \sigma_{w,j}^2)$ via **exact 9-point Gauss–Hermite quadrature**, optimised to tight convergence via **compiled C++17 OpenMP L-BFGS** with **Fellner–Schall REML spatial smoothness** estimation, cyclic phenology splines, observer–species detection factors, smooth interannual trends, and site-split validation.

## Key v0.2.0 Benchmark Highlights

- **Fully converged Flanders Odonata fit in 8.2 min on an 8-core laptop (1.09 CPU-hours):** On the publicly released **desensitized** Flanders Odonata archive from Fajgenblat et al. (2025, *Ecology Letters*; week-aggregated `linked_sightings_desensitized.csv`, 112,576 checklists × 50 species × 6,092 waterbodies × 15 years [2009–2023] × 441 observers), `occ_jsdm()` converges cleanly (`342` L-BFGS iterations, `final delta_ll = 0.12`, exact GH-marginalized log-likelihood `-588,147.2`) in **490.1 s (8.2 min on 8 threads; 1.09 CPU-h)**—roughly **~1,230× faster wall-clock / ~5,550× less CPU compute** than the 7-day, 36-core Stan HMC fit (6,048 CPU-h) in Fajgenblat et al. (2025). Both uncapped rank criteria stop naturally (**14 spatial GP** axes with REML smoothness $\lambda \in [0.038, 0.302]$, **17 observer** axes), persistent waterbody REs capture strong local heterogeneity (median $\hat{\sigma}_w = 2.24$, mean spatial signal $= 39.7\%$), REML phylogenetic signal is **10.8%** (matching the 11.3% posterior median in Fajgenblat et al. 2025), all **5/5 model blocks** are confirmed on 1,219 completely disjoint validation waterbodies (`FWER <= 0.05`), and GH-marginalized extrapolation across **all 93,135 standing waterbodies** takes **43.4 s**.
- **Calibrated 95% frequentist CI coverage across adversarial stress tests:** Across 20 Monte Carlo replicates with **active latent factors ($k_{\text{sp}}=2, k_{\text{obs}}=2$), persistent waterbody REs ($\sigma_w=0.7$), spatial confounding (`0.6`), and Odonata-level low detection (`-1.8` logit, ~14%)**, `autoJSDM` achieves **97.6%** (standard JSDM $k=2$ + confounding), **93.6%** (occupancy + LVs + RE), **93.7%** (+ spatial confounding), **96.2%** (+ low detection), **93.6%** (detection slopes), **95.0%** (exact Fisher/sandwich interannual trend slopes), and **94.2%** (fourth-corner trait matrix $G$)—versus **46.1%** for naive presence-absence JSDMs.
- **Automatic rank recovery & 100-replicate composite-null validation:** **0.00/0.00** false spatial or observer factors under the null ($k=0$ even with $\sigma_w=0.7$), **2.00/2** exact spatial rank recovery under low detection ($r(\hat{R}_{\text{sp}}, R^*) = 0.888$), and **0/100 (0.0%)** (`null_mode = "refit"`) / **1/100 (1.0%)** (`null_mode = "train_refit"`) false confirmations under a composite null environment (`zero_env = TRUE` with active LVs, spatial confounding, and waterbody REs) on independent site splits (`split_opportunistic_data(..., by = "site")`).

![Flanders Odonata 15-year occupancy trends and 93,135-waterbody richness maps](autoJSDM/man/figures/fig4_flanders_trends_maps.png)

## Repository Structure

- `autoJSDM/` — R/C++17 OpenMP package source, tests (`testthat`), and vignettes
- `benchmarks/` — Reproducible adversarial simulation (`01_coverage_and_bias.R`) and Flanders Odonata (`02_flanders_odonata.R`) benchmarks & figures
- `autoJSDM-paper/` — Preliminary manuscript draft (potential target journal: *Methods in Ecology and Evolution*, `autoJSDM.pdf`) and LaTeX source (`source/`)
- `docs/` — Generated `pkgdown` documentation website

## Installation

```r
remotes::install_github("tomwenseleers/autoJSDM", subdir = "autoJSDM")
```

See the [online documentation website](https://tomwenseleers.github.io/autoJSDM/) for full tutorials, API reference, `emmeans` / `marginaleffects` / `effects` / `DHARMa` S3 interoperability, and benchmark vignettes.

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