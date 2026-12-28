test_that("site-occupancy JSDM fits opportunistic data, recovers truth, and beats naive JSDM", {
  sim <- sim_opportunistic_jsdm(
    n_sites = 110, n_years = 6, n_species = 18,
    n_observers = 25, n_visits = 2200,
    k_latent = 2, k_obs = 2, mean_det_logit = -0.6, seed = 401
  )
  fit <- occ_jsdm(
    sim$Y,
    site = sim$visit_meta$site,
    year = sim$visit_meta$year,
    week = sim$visit_meta$week,
    observer = sim$visit_meta$observer,
    X_occ = sim$X_occ, X_det = sim$X_det,
    traits = sim$traits, phylo = sim$phylo, coords = sim$coords,
    max_rank = 4, max_obs_rank = 4, ncores = 2
  )
  expect_s3_class(fit, "autoJSDM")
  expect_equal(fit$mode, "occupancy")
  expect_true(all(is.finite(fit$beta)))
  expect_true(all(is.finite(fit$beta_det)))
  # EM log-likelihood should improve strongly from start to end
  expect_true(tail(fit$em_trace, 1L) > fit$em_trace[1L])
  # Accurate recovery of occupancy slopes, detection slopes, phenology, and trends
  r_occ <- cor(as.numeric(fit$beta[-1L, ]), as.numeric(sim$truth$beta_occ[-1L, ]))
  r_det <- cor(as.numeric(fit$beta_det[-1L, ]), as.numeric(sim$truth$beta_det[-1L, ]))
  r_phen <- cor(as.numeric(fit$phenology), as.numeric(sim$truth$phenology))
  expect_true(r_occ > 0.80)
  expect_true(r_det > 0.85)
  expect_true(r_phen > 0.80)
  # Latent spaces selected sensibly
  expect_true(fit$k_spatial >= 1L && fit$k_spatial <= 4L)
  expect_true(fit$k_obs >= 1L && fit$k_obs <= 4L)

  # Predictions: occupancy array, richness & slopes, phenology, trends
  psi_hat <- predict_occupancy(fit)
  expect_equal(dim(psi_hat), c(sim$n_sites, sim$n_years, ncol(sim$Y)))
  expect_true(cor(as.numeric(psi_hat), as.numeric(sim$truth$psi)) > 0.78)
  rich <- predict_richness(fit)
  expect_equal(dim(rich$richness), c(sim$n_sites, sim$n_years))
  ph <- predict_phenology(fit, "relative")
  expect_equal(dim(ph), c(52L, ncol(sim$Y)))
  tr <- predict_trends(fit)
  expect_equal(nrow(tr), sim$n_years * ncol(sim$Y))

  # Compare against naive collapsed presence-absence JSDM (ignoring imperfect detection)
  dat <- prep_opportunistic_data(
    sim$Y, site = sim$visit_meta$site, year = sim$visit_meta$year,
    X_occ = sim$X_occ, coords = sim$coords
  )
  # Mean occupancy across site-years is drastically underestimated by naive model
  naive_mean_occ <- mean(dat$any_seen)
  true_mean_occ  <- mean(sim$truth$psi)
  est_mean_occ   <- mean(psi_hat)
  expect_lt(abs(est_mean_occ - true_mean_occ), abs(naive_mean_occ - true_mean_occ))

  # Plots and S3 methods
  expect_output(print(fit), "Site-Occupancy")
  expect_output(summary(fit), "Environmental")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot(fit, "phenology"), "ggplot")
    expect_s3_class(plot(fit, "observer"), "ggplot")
    expect_s3_class(plot(fit, "trends"), "ggplot")
  }
})

test_that("prep_opportunistic_data ingests Fajgenblat datalist and supports spatiotemporal factors + OpenMP determinism", {
  sim <- sim_opportunistic_jsdm(
    n_sites = 70, n_years = 5, n_species = 12,
    n_observers = 15, n_visits = 1100,
    k_latent = 1, k_obs = 1, seed = 402
  )
  dat <- prep_opportunistic_data(
    sim$Y, site = sim$visit_meta$site, year = sim$visit_meta$year,
    week = sim$visit_meta$week, observer = sim$visit_meta$observer,
    X_occ = sim$X_occ, X_det = sim$X_det,
    traits = sim$traits, phylo = sim$phylo, coords = sim$coords
  )
  # Build Fajgenblat-style datalist and confirm identical ingestion
  dl <- list(
    Y = dat$Y, any_seen = dat$any_seen,
    site = dat$unit_site, year = dat$unit_year,
    start_visitid = dat$start_v, end_visitid = dat$end_v,
    week = dat$visit_week, observer = dat$visit_observer,
    occupancy_X = sim$X_occ, detection_X = sim$X_det,
    Tr = t(dat$traits), C = dat$phylo,
    N_sites = dat$n_sites, N_years = dat$n_years,
    N_weeks = dat$n_weeks, N_observers = dat$n_observers
  )
  dat2 <- prep_opportunistic_data(dl, coords = sim$coords)
  expect_equal(dat2$n_visits, dat$n_visits)
  expect_equal(dat2$n_units, dat$n_units)

  # Deterministic across 1 vs 2 OpenMP threads
  f1 <- occ_jsdm(dat, max_rank = 2, max_obs_rank = 2, max_st_rank = 1, max_em = 12, ncores = 1)
  f2 <- occ_jsdm(dat, max_rank = 2, max_obs_rank = 2, max_st_rank = 1, max_em = 12, ncores = 2)
  expect_equal(f1$loglik, f2$loglik, tolerance = 1e-6)
  expect_equal(f1$beta, f2$beta, tolerance = 1e-6)
})
