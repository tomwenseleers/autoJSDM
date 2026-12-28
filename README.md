# autoJSDM — Fast Generalised & Opportunistic Joint Species Distribution Modelling

[![Documentation](https://img.shields.io/badge/docs-pkgdown-00798c)](https://tomwenseleers.github.io/autoJSDM/)

**autoJSDM** is a fast, multithreaded R/C++17 OpenMP framework for frequentist penalised-likelihood **Joint Species Distribution Modelling (JSDM)** with **automatic latent-dimension selection** and **calibrated frequentist inference**. It unifies:

- **Standard (perfect-detection) JSDMs (`jsdm()`):** Bernoulli-logit, Poisson-log, Negative Binomial (NB2), Gaussian, and Gamma responses with native `NA` handling, environmental covariates, fourth-corner species traits, REML phylogenetic partial pooling (Pagel's $\rho$), and B-spline projected spatial GP latent factors.
- **Opportunistic Spatiotemporal Site-Occupancy JSDMs (`occ_jsdm()`):** Built for massive citizen-science checklist archives (GBIF, iNaturalist, eBird, Waarnemingen.be), jointly disentangling imperfect detection, cyclic seasonal phenology, observer-species detection biases, environmental & trait-phylogeny niches, smooth interannual trends, and spatial/spatiotemporal co-occurrence.

## Key Benchmark Highlights

- **~18,600× less CPU compute (~2,070× faster wall-clock) than Stan HMC:** On the full public Flanders Odonata archive from Fajgenblat et al. (2025, *Ecology Letters*; 112,576 checklists × 50 species × 6,092 waterbodies × 15 years × 441 observers), `occ_jsdm()` completes in **4.9 minutes (292.0 s) on 4 threads** (0.32 CPU-hours) vs. **7 days on 36 HPC cores** (6,048 CPU-hours) in Stan, and extrapolates yearly richness across **all 93,135 standing waterbodies in Flanders in 11.5 seconds**.
- **Calibrated 95% frequentist CI coverage:** Across 20 Monte Carlo replicates, `autoJSDM` achieves **95.3%** (standard sandwich), **95.6%** (occupancy slopes, Louis + site-clustered sandwich), and **93.6%** (detection slopes) empirical 95% coverage—versus **68.4%** for naive presence-absence JSDMs (which also fabricate **+0.197 logit/yr** spurious positive trends under rising citizen-science survey effort, compared to **-0.004** for `autoJSDM`).
- **Automatic latent-rank recovery & exact Universal Inference:** Zero false latent factors under the null ($k = 0$), accurate recovery of true spatial ($1.95/2$) and observer ($2.00/2$) ranks under signal, **0.0% null FWER** and **100% power** in simulation, and **18/18 model blocks & latent axes confirmed** on held-out Flanders Odonata validation visits at exact finite-sample $\text{FWER} \le 0.05$.

![Flanders Odonata 15-year occupancy trends and 93,135-waterbody richness maps](autoJSDM/man/figures/fig4_flanders_trends_maps.png)

## Repository Structure

- `autoJSDM/` — R/C++17 OpenMP package source, tests (`testthat`), and vignettes
- `benchmarks/` — Reproducible simulation (`01_coverage_and_bias.R`) and Flanders Odonata (`02_flanders_odonata.R`) benchmarks & figures
- `autoJSDM-paper/` — *Methods in Ecology and Evolution* formatted manuscript PDF (`autoJSDM.pdf`) and LaTeX source (`source/`)
- `docs/` — Generated `pkgdown` documentation website

## Installation

```r
remotes::install_github("tomwenseleers/autoJSDM", subdir = "autoJSDM")
```

See the [online documentation website](https://tomwenseleers.github.io/autoJSDM/) for full tutorials, API reference, and benchmark vignettes.

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
