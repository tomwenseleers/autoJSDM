test_that("autoJSDM vcov, simulate, emmeans, and marginaleffects work cleanly", {
  set.seed(14)
  sim <- sim_jsdm(n_sites = 60L, n_species = 8L, k_latent = 2L, family = "binomial", seed = 14L)
  fit <- jsdm(sim$Y, X = sim$X, coords = sim$coords, max_rank = 3L, ncores = 1L)

  V1 <- vcov(fit, species = 1L, type = "sandwich")
  expect_equal(nrow(V1), nrow(fit$beta))
  expect_equal(dim(simulate(fit, nsim = 5L, seed = 1L, species = 1L)), c(60L, 5L))

  X_env <- if (!is.null(fit$X_occ)) fit$X_occ else fit$X
  xnm <- setdiff(colnames(X_env), c("Intercept", "(Intercept)"))[1L]
  if (requireNamespace("emmeans", quietly = TRUE)) {
    em <- as.data.frame(emmeans::emmeans(fit, stats::as.formula(paste("~", xnm)),
                                         at = stats::setNames(list(c(-1, 1)), xnm),
                                         species = 1L, type = "response"))
    expect_equal(nrow(em), 2L)
    expect_true(all(is.finite(em$SE)))
  }
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    sl <- as.data.frame(marginaleffects::avg_slopes(fit, variables = xnm))
    expect_true(is.finite(sl$estimate) && is.finite(sl$std.error))
  }
})
