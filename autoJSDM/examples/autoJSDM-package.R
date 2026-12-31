# Quickstart: standard JSDM with traits/phylogeny and opportunistic site-occupancy JSDM
set.seed(1)

# 1. Standard presence-absence JSDM with traits, phylogeny, and spatial coordinates
sim <- sim_jsdm(n_sites = 55L, n_species = 10L, n_covs = 2L, n_traits = 2L,
                k_latent = 2L, family = "binomial", seed = 1L)
fit <- jsdm(sim$Y, X = sim$X, traits = sim$traits, phylo = sim$phylo,
            coords = sim$coords, max_rank = 3L, n_spatial_knots = 5L,
            ncores = 1L)
print(fit)
head(confint(fit, parm = "occupancy"), 4L)
round(species_associations(fit, "spatial")[1:4, 1:4], 2)

# 2. Opportunistic citizen-science spatiotemporal site-occupancy JSDM
sim_o <- sim_opportunistic_jsdm(n_sites = 30L, n_years = 4L, n_species = 8L,
                                n_observers = 8L, n_visits = 260L,
                                n_covs = 2L, n_traits = 1L,
                                k_latent = 1L, k_obs = 1L, seed = 2L)
fit_o <- occ_jsdm(sim_o$Y, site = sim_o$visit_meta$site,
                  year = sim_o$visit_meta$year, week = sim_o$visit_meta$week,
                  observer = sim_o$visit_meta$observer,
                  X_occ = sim_o$X_occ, X_det = sim_o$X_det,
                  coords = sim_o$coords, max_rank = 2L, max_obs_rank = 1L,
                  n_spatial_knots = 5L, n_phenology_knots = 6L,
                  max_em = 4L, max_lbfgs = 40L, n_outer_reml = 1L, ncores = 1L)
print(fit_o)
