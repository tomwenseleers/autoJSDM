# Simulating standard metacommunity and opportunistic citizen-science JSDM benchmarks
set.seed(31)

# 1. Standard JSDM with spatial confounding between environment and latent spatial fields
sim_std <- sim_jsdm(n_sites = 60L, n_species = 12L, n_covs = 2L, n_traits = 2L,
                    k_latent = 2L, family = "poisson", phylo_signal = 0.5,
                    spatial_signal = 0.75, spatial_cov_corr = 0.5, seed = 31L)
c(sites = nrow(sim_std$Y), species = ncol(sim_std$Y),
  mean_count = round(mean(sim_std$Y), 2))
round(sim_std$truth$G, 2)

# 2. Multi-year opportunistic checklist benchmark with imperfect detection & site random effects
sim_occ <- sim_opportunistic_jsdm(
  n_sites = 35L, n_years = 4L, n_species = 8L, n_observers = 10L,
  n_visits = 300L, n_covs = 2L, n_traits = 2L, k_latent = 1L, k_obs = 1L,
  site_re_sd = 0.6, mean_det_logit = -0.8, seed = 32L
)
# Compare naive visit-level detection frequency against true latent site-year occupancy
c(naive_detection_rate = round(mean(sim_occ$Y), 3),
  true_occupancy_rate  = round(mean(sim_occ$truth$z), 3))
head(sim_occ$visit_meta, 4L)
