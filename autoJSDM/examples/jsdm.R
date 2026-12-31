# Fitting standard multi-family JSDMs and opportunistic site-occupancy JSDMs
set.seed(11)

# 1. Standard Bernoulli-logit JSDM with traits, phylogeny, and spatial B-splines
sim <- sim_jsdm(n_sites = 60L, n_species = 12L, n_covs = 2L, n_traits = 2L,
                k_latent = 2L, family = "binomial", seed = 11L)
fit_bin <- jsdm(sim$Y, X = sim$X, traits = sim$traits, phylo = sim$phylo,
                coords = sim$coords, max_rank = 3L, n_spatial_knots = 5L,
                ncores = 1L)
print(fit_bin)
head(confint(fit_bin, parm = "traits"))

# 2. Overdispersed count JSDM (Negative Binomial NB2 with native NA support)
sim_nb <- sim_jsdm(n_sites = 50L, n_species = 10L, n_covs = 2L, n_traits = 1L,
                   k_latent = 1L, family = "nb", seed = 12L)
Y_nb <- sim_nb$Y
Y_nb[sample.int(length(Y_nb), 20L)] <- NA
fit_nb <- jsdm(Y_nb, X = sim_nb$X, family = "nb", max_rank = 3L, ncores = 1L)
c(nb_rank = fit_nb$k, est_theta = round(fit_nb$family$theta, 2))

# 3. Opportunistic citizen-science site-occupancy JSDM (dragonfly checklists)
sim_o <- sim_opportunistic_jsdm(n_sites = 32L, n_years = 4L, n_species = 8L,
                                n_observers = 8L, n_visits = 280L,
                                n_covs = 2L, n_traits = 1L,
                                k_latent = 1L, k_obs = 1L, seed = 13L)
fit_occ <- occ_jsdm(sim_o$Y, site = sim_o$visit_meta$site,
                    year = sim_o$visit_meta$year, week = sim_o$visit_meta$week,
                    observer = sim_o$visit_meta$observer,
                    X_occ = sim_o$X_occ, X_det = sim_o$X_det,
                    traits = sim_o$traits, phylo = sim_o$phylo,
                    coords = sim_o$coords, max_rank = 2L, max_obs_rank = 1L,
                    n_spatial_knots = 5L, n_phenology_knots = 6L,
                    max_em = 4L, max_lbfgs = 45L, n_outer_reml = 1L, ncores = 1L)
print(fit_occ)
