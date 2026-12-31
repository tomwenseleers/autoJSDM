# Disentangling ecological co-occurrence from observer-driven detection correlations
set.seed(28)
sim_o <- sim_opportunistic_jsdm(n_sites = 34L, n_years = 4L, n_species = 8L,
                                n_observers = 10L, n_visits = 300L,
                                n_covs = 2L, n_traits = 1L,
                                k_latent = 2L, k_obs = 1L, seed = 28L)
fit <- occ_jsdm(sim_o$Y, site = sim_o$visit_meta$site,
                year = sim_o$visit_meta$year, week = sim_o$visit_meta$week,
                observer = sim_o$visit_meta$observer,
                X_occ = sim_o$X_occ, X_det = sim_o$X_det,
                coords = sim_o$coords, max_rank = 2L, max_obs_rank = 2L,
                n_spatial_knots = 5L, n_phenology_knots = 6L,
                max_em = 4L, max_lbfgs = 45L, n_outer_reml = 1L, ncores = 1L)

# 1. Residual spatial interspecific co-occurrence correlation matrix
R_eco <- species_associations(fit, type = "spatial")
round(R_eco[1:5, 1:5], 2)

# 2. Observer-behaviour detection correlation matrix (species co-reported by specialists)
R_obs <- species_associations(fit, type = "observer")
round(R_obs[1:5, 1:5], 2)
