test_that("frequentist 95% confidence intervals achieve near-nominal coverage with latent factors and spatial confounding", {
  # Standard binomial JSDM WITH k=2 latent factors + spatial confounding
  sim <- sim_jsdm(n_sites = 180, n_species = 18, n_covs = 3, k_latent = 2,
                  spatial_cov_corr = 0.6, family = "binomial", seed = 501)
  fit <- jsdm(sim$Y, X = sim$X, traits = sim$traits, phylo = sim$phylo,
              coords = sim$coords, family = "binomial",
              partial_pooling = TRUE, max_rank = 4, ncores = 2)
  ci <- confint(fit, "occupancy", level = 0.95, type = "sandwich")
  ci_sl <- ci[ci$predictor != "Intercept", ]
  tr_sl <- as.numeric(sim$truth$beta[-1L, ])
  cov_std <- mean(ci_sl$lower <= tr_sl & tr_sl <= ci_sl$upper)
  expect_true(cov_std >= 0.84 && cov_std <= 1.0)

  # Opportunistic occupancy JSDM WITH latent factors, spatial confounding, site REs, and low detection
  sim_o <- sim_opportunistic_jsdm(
    n_sites = 140, n_years = 6, n_species = 18,
    n_observers = 25, n_visits = 3600,
    k_latent = 2, k_obs = 2, spatial_cov_corr = 0.6,
    site_re_sd = 0.7, mean_det_logit = -1.4, seed = 502
  )
  fit_o <- occ_jsdm(
    sim_o$Y, site = sim_o$visit_meta$site, year = sim_o$visit_meta$year,
    week = sim_o$visit_meta$week, observer = sim_o$visit_meta$observer,
    X_occ = sim_o$X_occ, X_det = sim_o$X_det,
    traits = sim_o$traits, phylo = sim_o$phylo, coords = sim_o$coords,
    partial_pooling = TRUE, site_re = TRUE, use_lbfgs = TRUE,
    max_rank = 4, max_obs_rank = 4, max_lbfgs = 100, n_outer_reml = 2,
    temporal_trends = TRUE, ncores = 2
  )
  ci_occ <- confint(fit_o, "occupancy", level = 0.95, type = "sandwich")
  ci_occ_sl <- ci_occ[ci_occ$predictor != "Intercept", ]
  tr_occ_sl <- as.numeric(sim_o$truth$beta_occ[-1L, ])
  cov_occ <- mean(ci_occ_sl$lower <= tr_occ_sl & tr_occ_sl <= ci_occ_sl$upper)
  expect_true(cov_occ >= 0.84 && cov_occ <= 1.0)

  ci_det <- confint(fit_o, "detection", level = 0.95, type = "sandwich")
  ci_det_sl <- ci_det[ci_det$predictor != "Intercept", ]
  tr_det_sl <- as.numeric(sim_o$truth$beta_det[-1L, ])
  cov_det <- mean(ci_det_sl$lower <= tr_det_sl & tr_det_sl <= ci_det_sl$upper)
  expect_true(cov_det >= 0.84 && cov_det <= 1.0)

  # Exact Fisher trend slope 95% CI coverage
  ci_tr <- confint(fit_o, "trends", level = 0.95, type = "sandwich")
  yr <- seq_len(sim_o$n_years) - mean(seq_len(sim_o$n_years))
  c_lin <- yr / sum(yr^2)
  tr_trend_sl <- as.numeric(crossprod(c_lin, sim_o$truth$trends))
  cov_tr <- mean(ci_tr$lower <= tr_trend_sl & tr_trend_sl <= ci_tr$upper)
  expect_true(cov_tr >= 0.80 && cov_tr <= 1.0)
})

test_that("Universal Inference validate_jsdm enforces site-splitting, controls composite-null FWER, and confirms signal", {
  # 1. Signal confirmation on site-level split
  sim <- sim_opportunistic_jsdm(
    n_sites = 120, n_years = 5, n_species = 16,
    n_observers = 20, n_visits = 2600,
    k_latent = 2, k_obs = 2, site_re_sd = 0.6, seed = 601
  )
  dat <- prep_opportunistic_data(
    sim$Y, site = sim$visit_meta$site, year = sim$visit_meta$year,
    week = sim$visit_meta$week, observer = sim$visit_meta$observer,
    X_occ = sim$X_occ, X_det = sim$X_det, coords = sim$coords
  )
  sp <- split_opportunistic_data(dat, frac_train = 0.70, by = "site", seed = 602)
  expect_equal(length(intersect(sp$train_sites, sp$val_sites)), 0L)

  fit_tr <- occ_jsdm(sp$train, max_rank = 3, max_obs_rank = 3,
                     max_lbfgs = 80, n_outer_reml = 2, ncores = 2)
  # Exact Wasserman composite-null Universal Inference (val_refit) confirms high-signal detection blocks
  val_ui <- validate_jsdm(fit_tr, sp$val, alpha = 0.05, control = "FWER", null_mode = "refit")
  expect_true(val_ui$confirmed[val_ui$term == "phenology"])
  # Site-split paired predictive validation (train_refit) has full power on occupancy & detection blocks!
  val_fwer <- validate_jsdm(fit_tr, sp$val, train_data = sp$train,
                            alpha = 0.05, control = "FWER", null_mode = "train_refit")
  val_fdr  <- validate_jsdm(fit_tr, sp$val, train_data = sp$train,
                            alpha = 0.05, control = "FDR", null_mode = "train_refit")
  expect_true(all(c("env_covariates", "phenology") %in% val_fwer$term))
  expect_true(val_fwer$confirmed[val_fwer$term == "env_covariates"])
  expect_true(val_fwer$confirmed[val_fwer$term == "phenology"])
  expect_true(sum(val_fdr$confirmed) >= sum(val_fwer$confirmed))

  # 2. Warning when overlapping sites are supplied for occupancy tests
  sp_vis <- split_opportunistic_data(dat, frac_train = 0.70, by = "visit", seed = 603)
  expect_warning(
    validate_jsdm(fit_tr, sp_vis$val, tests = "env", null_mode = "fixed"),
    "share .* sites"
  )

  # 3. Composite-null check: zero_env = TRUE WITH active spatial/observer/RE structure must NOT confirm env!
  sim_null <- sim_opportunistic_jsdm(
    n_sites = 120, n_years = 5, n_species = 16,
    n_observers = 20, n_visits = 2400,
    k_latent = 2, k_obs = 2, spatial_cov_corr = 0.6,
    site_re_sd = 0.7, zero_env = TRUE, seed = 604
  )
  dat_n <- prep_opportunistic_data(
    sim_null$Y, site = sim_null$visit_meta$site, year = sim_null$visit_meta$year,
    week = sim_null$visit_meta$week, observer = sim_null$visit_meta$observer,
    X_occ = sim_null$X_occ, X_det = sim_null$X_det, coords = sim_null$coords
  )
  sp_n <- split_opportunistic_data(dat_n, frac_train = 0.65, by = "site", seed = 605)
  fit_n <- occ_jsdm(sp_n$train, max_rank = 3, max_obs_rank = 3,
                    max_lbfgs = 80, n_outer_reml = 2, ncores = 2)
  val_n_ui <- validate_jsdm(fit_n, sp_n$val, tests = "env", alpha = 0.05,
                            control = "FWER", null_mode = "refit")
  val_n_tr <- validate_jsdm(fit_n, sp_n$val, train_data = sp_n$train, tests = "env",
                            alpha = 0.05, control = "FWER", null_mode = "train_refit")
  expect_false(val_n_ui$confirmed[1L])
  expect_false(val_n_tr$confirmed[1L])
})
