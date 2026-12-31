# Extrapolating occupancy, species richness, flight phenology, and interannual trends
set.seed(29)
sim_o <- sim_opportunistic_jsdm(n_sites = 34L, n_years = 4L, n_species = 8L,
                                n_observers = 8L, n_visits = 280L,
                                n_covs = 2L, n_traits = 1L,
                                k_latent = 1L, k_obs = 1L, seed = 29L)
fit <- occ_jsdm(sim_o$Y, site = sim_o$visit_meta$site,
                year = sim_o$visit_meta$year, week = sim_o$visit_meta$week,
                observer = sim_o$visit_meta$observer,
                X_occ = sim_o$X_occ, X_det = sim_o$X_det,
                coords = sim_o$coords, max_rank = 2L, max_obs_rank = 1L,
                n_spatial_knots = 5L, n_phenology_knots = 6L,
                max_em = 4L, max_lbfgs = 45L, n_outer_reml = 1L, ncores = 1L)

# Target unsampled wetlands across an environmental gradient
X_new <- matrix(c(-1.2, 0.0, 1.2, 0.8, -0.4, 0.6, -0.6, 0.4), 4L, 2L,
                dimnames = list(paste0("Wetland", 1:4), colnames(sim_o$X_occ)))
coords_new <- matrix(c(-0.6, -0.2, 0.3, 0.7, -0.5, 0.4, -0.3, 0.5), 4L, 2L)

# 1. Marginal occupancy probabilities across new sites x years x species
psi_new <- predict_occupancy(fit, X_new = X_new, coords_new = coords_new,
                             type = "response")
dim(psi_new)
round(psi_new[, 1L, 1:4], 2)

# 2. Expected species richness trajectories and yearly richness change per wetland
rich <- predict_richness(fit, X_new = X_new, coords_new = coords_new)
round(rich$richness, 2)
round(rich$slope_per_year, 3)

# 3. Peak seasonal activity week per species from cyclic phenology splines
phen_rel <- predict_phenology(fit, scale = "relative")
apply(phen_rel, 2L, which.max)

# 4. Regional mean occupancy trajectories with 95% sandwich confidence bands
trends_df <- predict_trends(fit, level = 0.95, ci_type = "sandwich")
head(trends_df, 6L)
