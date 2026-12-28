test_that("frequentist 95% confidence intervals achieve near-nominal coverage", {
  # Standard binomial JSDM without pooling (pure MLE asymptotics)
  sim <- sim_jsdm(n_sites = 180, n_species = 20, n_covs = 3, k_latent = 0,
                  family = "binomial", seed = 501)
  fit <- jsdm(sim$Y, X = sim$X, family = "binomial", partial_pooling = FALSE,
              max_rank = 0, ncores = 1)
  ci <- confint(fit, "occupancy", level = 0.95, type = "sandwich")
  truth_vec <- as.numeric(sim$truth$beta)
  cov_std <- mean(ci$lower <= truth_vec & truth_vec <= ci$upper)
  expect_true(cov_std >= 0.88 && cov_std <= 0.99)

  # Opportunistic occupancy JSDM (Louis observed-info + site-clustered sandwich)
  sim_o <- sim_opportunistic_jsdm(
    n_sites = 140, n_years = 5, n_species = 16,
    n_observers = 20, n_visits = 2600,
    k_latent = 0, k_obs = 0, mean_det_logit = -0.3, seed = 502
  )
  fit_o <- occ_jsdm(
    sim_o$Y, site = sim_o$visit_meta$site, year = sim_o$visit_meta$year,
    week = sim_o$visit_meta$week, observer = sim_o$visit_meta$observer,
    X_occ = sim_o$X_occ, X_det = sim_o$X_det,
    partial_pooling = TRUE, max_rank = 0, max_obs_rank = 0,
    temporal_trends = TRUE, ncores = 2
  )
  ci_occ <- confint(fit_o, "occupancy", level = 0.95, type = "sandwich")
  ci_occ_sl <- ci_occ[ci_occ$predictor != "Intercept", ]
  tr_occ_sl <- as.numeric(sim_o$truth$beta_occ[-1L, ])
  cov_occ <- mean(ci_occ_sl$lower <= tr_occ_sl & tr_occ_sl <= ci_occ_sl$upper)
  expect_true(cov_occ >= 0.85 && cov_occ <= 0.995)

  ci_det <- confint(fit_o, "detection", level = 0.95, type = "sandwich")
  ci_det_sl <- ci_det[ci_det$predictor != "Intercept", ]
  tr_det_sl <- as.numeric(sim_o$truth$beta_det[-1L, ])
  cov_det <- mean(ci_det_sl$lower <= tr_det_sl & tr_det_sl <= ci_det_sl$upper)
  expect_true(cov_det >= 0.85 && cov_det <= 0.995)
})

test_that("Universal Inference validate_jsdm controls null FWER/FDR and confirms real signal", {
  # Signal split-sample validation on occupancy JSDM
  sim <- sim_opportunistic_jsdm(
    n_sites = 100, n_years = 5, n_species = 16,
    n_observers = 20, n_visits = 2400,
    k_latent = 2, k_obs = 2, seed = 601
  )
  set.seed(602)
  idx_tr <- sample.int(nrow(sim$Y), floor(0.65 * nrow(sim$Y)))
  idx_va <- setdiff(seq_len(nrow(sim$Y)), idx_tr)
  dat_tr <- prep_opportunistic_data(
    sim$Y[idx_tr, ], site = sim$visit_meta$site[idx_tr],
    year = sim$visit_meta$year[idx_tr], week = sim$visit_meta$week[idx_tr],
    observer = sim$visit_meta$observer[idx_tr],
    X_occ = sim$X_occ, X_det = sim$X_det[idx_tr, , drop = FALSE],
    coords = sim$coords, n_sites = sim$n_sites, n_years = sim$n_years,
    n_weeks = sim$n_weeks, n_observers = sim$n_observers
  )
  dat_va <- prep_opportunistic_data(
    sim$Y[idx_va, ], site = sim$visit_meta$site[idx_va],
    year = sim$visit_meta$year[idx_va], week = sim$visit_meta$week[idx_va],
    observer = sim$visit_meta$observer[idx_va],
    X_occ = sim$X_occ, X_det = sim$X_det[idx_va, , drop = FALSE],
    coords = sim$coords, n_sites = sim$n_sites, n_years = sim$n_years,
    n_weeks = sim$n_weeks, n_observers = sim$n_observers
  )
  fit_tr <- occ_jsdm(dat_tr, max_rank = 3, max_obs_rank = 3, ncores = 2)
  val_fwer <- validate_jsdm(fit_tr, dat_va, alpha = 0.05, control = "FWER")
  val_fdr  <- validate_jsdm(fit_tr, dat_va, alpha = 0.05, control = "FDR")
  expect_true(all(c("env_covariates", "phenology") %in% val_fwer$term))
  expect_true(val_fwer$confirmed[val_fwer$term == "env_covariates"])
  expect_true(val_fwer$confirmed[val_fwer$term == "phenology"])
  expect_true(sum(val_fdr$confirmed) >= sum(val_fwer$confirmed))

  # Pure null validation: completely scrambled validation responses should NOT confirm!
  set.seed(603)
  sim_null <- sim_jsdm(n_sites = 90, n_species = 15, k_latent = 0, family = "binomial", seed = 603)
  # Fit on noisy X, validate on independent pure-noise Y_val
  fit_std <- jsdm(sim_null$Y, X = sim_null$X, max_rank = 2, ncores = 1)
  Y_pure_null <- matrix(rbinom(90 * 15, 1L, 0.4), 90, 15)
  val_null <- validate_jsdm(fit_std, list(Y = Y_pure_null, X = sim_null$X),
                            alpha = 0.05, control = "FWER")
  expect_false(any(val_null$confirmed))
})
