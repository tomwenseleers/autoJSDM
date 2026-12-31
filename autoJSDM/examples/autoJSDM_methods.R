# S3 print(), summary(), coef(), predict(), and ggplot2 plot() methods for autoJSDM
set.seed(23)
sim_o <- sim_opportunistic_jsdm(n_sites = 32L, n_years = 4L, n_species = 8L,
                                n_observers = 8L, n_visits = 280L,
                                n_covs = 2L, n_traits = 2L,
                                k_latent = 1L, k_obs = 1L, seed = 23L)
fit <- occ_jsdm(sim_o$Y, site = sim_o$visit_meta$site,
                year = sim_o$visit_meta$year, week = sim_o$visit_meta$week,
                observer = sim_o$visit_meta$observer,
                X_occ = sim_o$X_occ, X_det = sim_o$X_det,
                traits = sim_o$traits, phylo = sim_o$phylo,
                coords = sim_o$coords, max_rank = 2L, max_obs_rank = 1L,
                n_spatial_knots = 5L, n_phenology_knots = 6L,
                max_em = 4L, max_lbfgs = 45L, n_outer_reml = 1L, ncores = 1L)

# Inspect fit summary, coefficients, and new-site occupancy predictions
print(fit)
summary(fit)
betas <- coef(fit)
round(betas$occupancy[, 1:4], 2)

X_new <- matrix(c(-1, 0, 1, 0.5, -0.5, 0.2), 3L, 2L,
                dimnames = list(paste0("NewPond", 1:3), colnames(sim_o$X_occ)))
coords_new <- matrix(c(-0.4, 0.0, 0.4, 0.3, -0.2, 0.1), 3L, 2L)
pred_psi <- predict(fit, newdata = X_new, coords_new = coords_new, type = "response")
dim(pred_psi) # new sites x years x species

# Publication-ready ggplot2 visualisations (when ggplot2 is installed)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(plot(fit, type = "associations"))
  print(plot(fit, type = "effects"))
  print(plot(fit, type = "traits"))
  print(plot(fit, type = "phenology"))
  print(plot(fit, type = "trends"))
  if (fit$k_obs > 0L) print(plot(fit, type = "observer"))
}
