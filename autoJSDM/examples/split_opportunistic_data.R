# Splitting opportunistic checklist data by independent sites vs visits for validation
set.seed(22)
sim_o <- sim_opportunistic_jsdm(n_sites = 32L, n_years = 4L, n_species = 8L,
                                n_observers = 8L, n_visits = 260L,
                                n_covs = 2L, n_traits = 1L,
                                k_latent = 1L, k_obs = 1L, seed = 22L)
dat <- prep_opportunistic_data(
  Y = sim_o$Y, site = sim_o$visit_meta$site, year = sim_o$visit_meta$year,
  week = sim_o$visit_meta$week, observer = sim_o$visit_meta$observer,
  X_occ = sim_o$X_occ, X_det = sim_o$X_det, coords = sim_o$coords,
  n_sites = sim_o$n_sites, n_years = sim_o$n_years,
  n_weeks = sim_o$n_weeks, n_observers = sim_o$n_observers
)

# 1. Site-level split (required for strictly independent occupancy validation)
sp_site <- split_opportunistic_data(dat, frac_train = 0.75, by = "site", seed = 1L)
c(train_sites  = length(sp_site$train_sites),
  val_sites    = length(sp_site$val_sites),
  site_overlap = length(intersect(sp_site$train_sites, sp_site$val_sites)),
  train_visits = sp_site$train$n_visits,
  val_visits   = sp_site$val$n_visits)

# 2. Visit-level split (for visit-level detection/phenology/observer hypotheses)
sp_vis <- split_opportunistic_data(dat, frac_train = 0.75, by = "visit", seed = 1L)
c(train_visits = sp_vis$train$n_visits, val_visits = sp_vis$val$n_visits)
