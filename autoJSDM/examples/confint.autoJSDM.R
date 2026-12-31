# Calibrated frequentist confidence intervals (Louis + spatial-Schur + Huber-White sandwich)
set.seed(24)
sim_o <- sim_opportunistic_jsdm(n_sites = 34L, n_years = 4L, n_species = 8L,
                                n_observers = 8L, n_visits = 300L,
                                n_covs = 2L, n_traits = 2L,
                                k_latent = 1L, k_obs = 1L, seed = 24L)
fit <- occ_jsdm(sim_o$Y, site = sim_o$visit_meta$site,
                year = sim_o$visit_meta$year, week = sim_o$visit_meta$week,
                observer = sim_o$visit_meta$observer,
                X_occ = sim_o$X_occ, X_det = sim_o$X_det,
                traits = sim_o$traits, phylo = sim_o$phylo,
                coords = sim_o$coords, max_rank = 2L, max_obs_rank = 1L,
                n_spatial_knots = 5L, n_phenology_knots = 6L,
                max_em = 4L, max_lbfgs = 45L, n_outer_reml = 1L, ncores = 1L)

# 1. Occupancy slope CIs (site-clustered Huber-White sandwich vs observed information)
ci_occ  <- confint(fit, parm = "occupancy", level = 0.95, type = "sandwich")
ci_obs  <- confint(fit, parm = "occupancy", level = 0.95, type = "observed")
head(ci_occ[, c("predictor", "species", "estimate", "se", "lower", "upper", "significant")], 5L)

# 2. Visit-level detection slopes, fourth-corner trait effects, and yearly trend slopes
head(confint(fit, parm = "detection")[, c("predictor", "species", "estimate", "se")], 4L)
confint(fit, parm = "traits")[, c("predictor", "trait", "estimate", "se", "p_value")]
confint(fit, parm = "trends")[, c("species", "slope_per_year", "se", "lower", "upper")]
