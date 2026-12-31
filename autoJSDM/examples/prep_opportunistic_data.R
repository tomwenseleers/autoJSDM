# Organising raw citizen-science species checklists into contiguous site-year blocks
set.seed(21)
sim_o <- sim_opportunistic_jsdm(n_sites = 30L, n_years = 4L, n_species = 8L,
                                n_observers = 8L, n_visits = 240L,
                                n_covs = 2L, n_traits = 2L,
                                k_latent = 1L, k_obs = 1L, seed = 21L)

# Bundle raw visit checklists, environmental predictors, traits, phylogeny, and coords
dat <- prep_opportunistic_data(
  Y        = sim_o$Y,
  site     = sim_o$visit_meta$site,
  year     = sim_o$visit_meta$year,
  week     = sim_o$visit_meta$week,
  observer = sim_o$visit_meta$observer,
  X_occ    = sim_o$X_occ,
  X_det    = sim_o$X_det,
  traits   = sim_o$traits,
  phylo    = sim_o$phylo,
  coords   = sim_o$coords,
  n_sites  = sim_o$n_sites,
  n_years  = sim_o$n_years,
  n_weeks  = sim_o$n_weeks,
  n_observers = sim_o$n_observers
)

c(visits = dat$n_visits, site_years = dat$n_units,
  sites = dat$n_sites, species = dat$n_species)
# Naive site-year detection rate across species before accounting for imperfect detection
round(colMeans(dat$any_seen), 2)

# Pass the prepared autoJSDM_data object directly into occ_jsdm()
fit <- occ_jsdm(dat, max_rank = 2L, max_obs_rank = 1L,
                n_spatial_knots = 5L, n_phenology_knots = 6L,
                max_em = 4L, max_lbfgs = 40L, n_outer_reml = 1L, ncores = 1L)
fit$loglik
