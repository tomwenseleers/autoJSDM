test_that("standard JSDM supports all exponential families and native NA", {
  for (fam in c("binomial", "poisson", "nb", "gaussian")) {
    sim <- sim_jsdm(n_sites = 90, n_species = 16, k_latent = 2, family = fam, seed = 101)
    Y_na <- sim$Y
    Y_na[sample.int(length(Y_na), 40)] <- NA_real_
    fit <- jsdm(Y_na, X = sim$X, family = fam, traits = sim$traits,
                phylo = sim$phylo, coords = sim$coords, max_rank = 4, ncores = 1)
    expect_s3_class(fit, "autoJSDM")
    expect_equal(fit$mode, "standard")
    expect_equal(dim(fit$beta), c(ncol(sim$X) + 1L, ncol(sim$Y)))
    expect_true(all(is.finite(fit$beta)))
    expect_true(all(is.finite(fit$se_obs)))
    expect_true(all(is.finite(fit$se_sand)))
    expect_true(cor(as.numeric(fit$beta[-1L, ]), as.numeric(sim$truth$beta[-1L, ])) > 0.70)
    expect_true(is.finite(fit$phylo_signal) && fit$phylo_signal >= 0 && fit$phylo_signal <= 1)
    expect_equal(dim(species_associations(fit)), c(16L, 16L))
    expect_equal(dim(predict(fit, newdata = sim$X[1:10, ], coords_new = sim$coords[1:10, ])), c(10L, 16L))
  }

  # Positive Gamma family smoke test
  set.seed(102)
  X <- matrix(rnorm(80 * 2), 80, 2)
  B <- matrix(rnorm(3 * 10, 0, 0.4), 3, 10); B[1L, ] <- 1.0
  mu <- exp(cbind(1, X) %*% B)
  Y_gam <- matrix(rgamma(80 * 10, shape = 6, rate = 6 / as.numeric(mu)), 80, 10)
  fit_g <- jsdm(Y_gam, X = X, family = "gamma", max_rank = 3, ncores = 1)
  expect_s3_class(fit_g, "autoJSDM")
  expect_true(cor(as.numeric(fit_g$beta[-1L, ]), as.numeric(B[-1L, ])) > 0.85)
})

test_that("standard JSDM automatic rank selection distinguishes k = 0 from k = 2", {
  sim0 <- sim_jsdm(n_sites = 120, n_species = 20, k_latent = 0, family = "gaussian", seed = 201)
  fit0 <- jsdm(sim0$Y, X = sim0$X, family = "gaussian", ic = "support", max_rank = 4, ncores = 1)
  expect_equal(fit0$k, 0L)

  sim2 <- sim_jsdm(n_sites = 120, n_species = 20, k_latent = 2, family = "gaussian", seed = 202)
  fit2 <- jsdm(sim2$Y, X = sim2$X, family = "gaussian", ic = "prediction", max_rank = 5, ncores = 1)
  expect_equal(fit2$k, 2L)
  expect_true(cor(as.numeric(fit2$R_sp), as.numeric(sim2$truth$R_sp)) > 0.80)
})

test_that("S3 print, summary, coef, confint, and ggplot2 plots work cleanly", {
  sim <- sim_jsdm(n_sites = 80, n_species = 14, k_latent = 2, family = "binomial", seed = 301)
  fit <- jsdm(sim$Y, X = sim$X, traits = sim$traits, phylo = sim$phylo,
              coords = sim$coords, max_rank = 3, ncores = 1)
  expect_output(print(fit), "autoJSDM")
  expect_output(summary(fit), "Fourth-corner")
  expect_equal(dim(coef(fit)), dim(fit$beta))
  ci_occ <- confint(fit, "occupancy")
  ci_tr  <- confint(fit, "traits")
  expect_true(all(ci_occ$lower < ci_occ$upper))
  expect_true(all(ci_tr$lower < ci_tr$upper))
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(fit, "associations"), "ggplot")
    expect_s3_class(plot(fit, "effects"), "ggplot")
    expect_s3_class(plot(fit, "traits"), "ggplot")
  }
})
