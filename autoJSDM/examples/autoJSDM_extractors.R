# Standard stats extractors (vcov, logLik, nobs, simulate) & ecosystem methods
set.seed(25)
sim <- sim_jsdm(n_sites = 60L, n_species = 10L, n_covs = 2L, n_traits = 1L,
                k_latent = 1L, family = "binomial", seed = 25L)
fit <- jsdm(sim$Y, X = sim$X, traits = sim$traits, coords = sim$coords,
            max_rank = 2L, n_spatial_knots = 5L, ncores = 1L)

# Standard R model extractors
nobs(fit)
logLik(fit)
formula(fit)
attr(terms(fit), "term.labels")
head(model.frame(fit), 4L)

# Site-clustered Huber-White sandwich vs observed Fisher covariance for species 1
round(vcov(fit, species = 1L, type = "sandwich"), 4)
round(vcov(fit, species = 1L, type = "observed"), 4)

# Posterior predictive response simulations for goodness-of-fit diagnostics
head(simulate(fit, nsim = 3L, seed = 1L, species = 1L), 5L)

# Interoperability with emmeans, marginaleffects, and effects when installed
if (requireNamespace("emmeans", quietly = TRUE)) {
  print(emmeans::emmeans(fit, ~ env1, at = list(env1 = c(-1, 0, 1)),
                         species = 1L, type = "response"))
}
if (requireNamespace("marginaleffects", quietly = TRUE)) {
  print(marginaleffects::avg_slopes(fit, variables = "env1"))
}
if (requireNamespace("effects", quietly = TRUE)) {
  eff <- effects::Effect("env1", fit, species = 1L)
  print(summary(eff))
}
