# Exact finite-sample split-sample Universal Inference for standard & occupancy JSDMs
set.seed(26)

# 1. Standard JSDM: split into independent training and held-out validation sites
sim <- sim_jsdm(n_sites = 75L, n_species = 10L, n_covs = 2L, n_traits = 1L,
                k_latent = 1L, family = "binomial", seed = 26L)
idx_tr <- 1:50; idx_va <- 51:75
fit_tr <- jsdm(sim$Y[idx_tr, ], X = sim$X[idx_tr, , drop = FALSE],
               coords = sim$coords[idx_tr, , drop = FALSE],
               max_rank = 2L, n_spatial_knots = 5L, ncores = 1L)

val_std <- validate_jsdm(
  fit_tr,
  newdata = list(Y = sim$Y[idx_va, ],
                 X = sim$X[idx_va, , drop = FALSE],
                 coords = sim$coords[idx_va, , drop = FALSE]),
  control = "FWER", null_mode = "refit"
)
val_std[, c("term", "log_e", "p_value", "confirmed")]

# 2. Opportunistic site-occupancy JSDM with strict site-level splitting
sim_o <- sim_opportunistic_jsdm(n_sites = 32L, n_years = 4L, n_species = 6L,
                                n_observers = 6L, n_visits = 260L,
                                n_covs = 2L, n_traits = 1L,
                                k_latent = 0L, k_obs = 0L, seed = 27L)
dat <- prep_opportunistic_data(
  Y = sim_o$Y, site = sim_o$visit_meta$site, year = sim_o$visit_meta$year,
  week = sim_o$visit_meta$week, observer = sim_o$visit_meta$observer,
  X_occ = sim_o$X_occ, X_det = sim_o$X_det, coords = sim_o$coords,
  n_sites = sim_o$n_sites, n_years = sim_o$n_years,
  n_weeks = sim_o$n_weeks, n_observers = sim_o$n_observers
)
sp <- split_opportunistic_data(dat, frac_train = 0.70, by = "site", seed = 1L)
fit_o <- occ_jsdm(sp$train, max_rank = 0L, max_obs_rank = 0L,
                  n_phenology_knots = 6L, max_em = 3L, max_lbfgs = 35L,
                  n_outer_reml = 1L, ncores = 1L)

# Exact composite-null Universal Inference (FWER) & site-paired predictive check (FDR)
validate_jsdm(fit_o, newdata = sp$val, tests = c("env", "phenology"),
              control = "FWER", null_mode = "refit", max_null_iter = 25L)
validate_jsdm(fit_o, newdata = sp$val, tests = c("env", "phenology"),
              control = "FDR", null_mode = "train_refit",
              train_data = sp$train, max_null_iter = 25L)
