#' Simulate Standard or Opportunistic Spatiotemporal Site-Occupancy JSDM Datasets
#'
#' Generate synthetic metacommunity datasets with known ground-truth parameters
#' for testing frequentist coverage, imperfect-detection bias correction,
#' automatic latent-dimension recovery, trait-environment partial pooling, and
#' phylogenetic signal estimation.
#'
#' @param n_sites Number of sites (default \code{120L}).
#' @param n_species Number of species (default \code{25L}).
#' @param n_covs Number of environmental covariates excluding intercept (default \code{3L}).
#' @param n_traits Number of species traits excluding intercept (default \code{2L}).
#' @param k_latent Number of true residual latent co-occurrence factors (default \code{2L}).
#' @param family Distribution for \code{sim_jsdm()}: \code{"binomial"},
#'   \code{"poisson"}, \code{"nb"}, or \code{"gaussian"}.
#' @param phylo_signal True phylogenetic signal \eqn{\rho \in [0, 1]} (default \code{0.4}).
#' @param spatial_signal True spatial signal fraction of latent factors in \code{[0, 1]} (default \code{0.7}).
#' @param spatial_cov_corr Fraction of environmental covariate variance that is
#'   spatially autocorrelated (in \code{[0, 1]}, default \code{0}; set e.g.
#'   \code{0.6} to simulate spatial confounding between covariates and latent
#'   spatial factors).
#' @param site_re_sd Standard deviation of persistent species-specific
#'   unstructured site/waterbody random effects shared across years in
#'   \code{sim_opportunistic_jsdm()} (default \code{0}).
#' @param zero_env Logical; set all non-intercept environmental slopes to zero
#'   (useful for null-environment Universal Inference benchmarks; default \code{FALSE}).
#' @param n_years Number of years for \code{sim_opportunistic_jsdm()} (default \code{6L}).
#' @param n_observers Number of citizen-science observers (default \code{30L}).
#' @param n_visits Total number of opportunistic visits across sites and years (default \code{1500L}).
#' @param k_obs Number of true observer-species detection latent factors (default \code{2L}).
#' @param mean_det_logit Baseline mean detection logit (default \code{-1.0},
#'   corresponding to ~27\% detection probability at peak phenology).
#' @param seed Optional RNG seed.
#' @return A named list containing simulated observations, covariates, traits,
#'   phylogenetic correlation matrix, spatial coordinates, and a \code{truth}
#'   list with all generating parameters.
#' @example examples/sim_jsdm.R
#' @name sim_jsdm
#' @export
sim_jsdm <- function(n_sites = 120L, n_species = 25L, n_covs = 3L,
                     n_traits = 2L, k_latent = 2L,
                     family = c("binomial", "poisson", "nb", "gaussian"),
                     phylo_signal = 0.4, spatial_signal = 0.7,
                     spatial_cov_corr = 0.0, zero_env = FALSE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  family <- match.arg(family)
  sp_names <- sprintf("Sp%02d", seq_len(n_species))
  site_names <- sprintf("Site%03d", seq_len(n_sites))

  coords <- matrix(stats::runif(2L * n_sites, -1, 1), n_sites, 2L)
  colnames(coords) <- c("x", "y")
  D_sp <- as.matrix(stats::dist(coords))
  K_sp <- exp(-0.5 * (D_sp / 0.55)^2) + diag(1e-6, n_sites)
  L_sp <- t(chol(K_sp))

  X_raw <- matrix(stats::rnorm(n_sites * n_covs), n_sites, n_covs)
  if (spatial_cov_corr > 0 && n_covs > 0L) {
    X_sp <- scale(L_sp %*% matrix(stats::rnorm(n_sites * n_covs), n_sites, n_covs))
    X_raw <- scale(sqrt(spatial_cov_corr) * X_sp + sqrt(1 - spatial_cov_corr) * X_raw)
  }
  X <- cbind(Intercept = 1, X_raw)
  colnames(X)[-1L] <- paste0("env", seq_len(n_covs))
  rownames(X) <- site_names

  Tr <- cbind(Intercept = 1, matrix(stats::rnorm(n_species * n_traits), n_species, n_traits))
  colnames(Tr)[-1L] <- paste0("trait", seq_len(n_traits))
  rownames(Tr) <- sp_names

  # Exponential phylogenetic correlation from latent 1-D evolutionary positions
  ev_pos <- sort(stats::runif(n_species, 0, 4))
  C_phylo <- exp(-as.matrix(stats::dist(ev_pos)) / 0.8)
  dimnames(C_phylo) <- list(sp_names, sp_names)
  Cr <- phylo_signal * C_phylo + (1 - phylo_signal) * diag(n_species)
  L_c <- t(chol(Cr))

  # True fourth-corner trait effects G (P x Q) and species slopes beta (P x S)
  P <- ncol(X); Q <- ncol(Tr)
  G_true <- matrix(0, P, Q, dimnames = list(colnames(X), colnames(Tr)))
  G_true[1L, 1L] <- if (family == "binomial") -0.2 else 0.6
  if (!isTRUE(zero_env)) {
    if (P >= 2L && Q >= 2L) G_true[2L, 2L] <- 0.8
    if (P >= 3L && Q >= 3L) G_true[3L, 3L] <- -0.7
  }
  sd_cov <- c(0.6, rep(if (isTRUE(zero_env)) 0.0 else 0.55, P - 1L))
  E_beta <- (matrix(stats::rnorm(P * n_species), P, n_species) * sd_cov) %*% t(L_c)
  beta_true <- G_true %*% t(Tr) + E_beta
  dimnames(beta_true) <- list(colnames(X), sp_names)

  # Latent co-occurrence factors (mix of smooth spatial GP + unstructured noise)
  if (k_latent > 0L) {
    U_str <- L_sp %*% matrix(stats::rnorm(n_sites * k_latent), n_sites, k_latent)
    U_str <- scale(U_str)
    U_unstr <- scale(matrix(stats::rnorm(n_sites * k_latent), n_sites, k_latent))
    U_true <- sqrt(spatial_signal) * U_str + sqrt(1 - spatial_signal) * U_unstr
    V_true <- matrix(stats::rnorm(n_species * k_latent, sd = 0.85), n_species, k_latent)
    LV_true <- tcrossprod(U_true, V_true)
    R_true <- stats::cov2cor(tcrossprod(V_true) + diag(1e-6, n_species))
  } else {
    U_true <- matrix(0, n_sites, 0L); V_true <- matrix(0, n_species, 0L)
    LV_true <- matrix(0, n_sites, n_species)
    R_true <- diag(1.0, n_species)
  }
  dimnames(R_true) <- list(sp_names, sp_names)

  eta_true <- X %*% beta_true + LV_true
  Y <- switch(family,
    binomial = matrix(stats::rbinom(n_sites * n_species, 1L, stats::plogis(eta_true)), n_sites, n_species),
    poisson  = matrix(stats::rpois(n_sites * n_species, exp(pmin(6, eta_true))), n_sites, n_species),
    nb       = matrix(stats::rnbinom(n_sites * n_species, mu = exp(pmin(6, eta_true)), size = 3), n_sites, n_species),
    gaussian = eta_true + matrix(stats::rnorm(n_sites * n_species, sd = 0.7), n_sites, n_species)
  )
  dimnames(Y) <- list(site_names, sp_names)

  list(
    Y = Y, X = X[, -1L, drop = FALSE], traits = Tr[, -1L, drop = FALSE],
    phylo = C_phylo, coords = coords, family = family,
    truth = list(beta = beta_true, G = G_true, phylo_signal = phylo_signal,
                 U = U_true, V = V_true, eta = eta_true, R_sp = R_true,
                 k_latent = k_latent)
  )
}

#' @rdname sim_jsdm
#' @export
sim_opportunistic_jsdm <- function(n_sites = 100L, n_years = 6L, n_species = 20L,
                                   n_observers = 30L, n_visits = 1600L,
                                   n_covs = 3L, n_traits = 2L,
                                   k_latent = 2L, k_obs = 2L,
                                   phylo_signal = 0.35, spatial_signal = 0.75,
                                   spatial_cov_corr = 0.0, site_re_sd = 0.0,
                                   zero_env = FALSE,
                                   mean_det_logit = -0.8, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  sp_names <- sprintf("Sp%02d", seq_len(n_species))

  # 1. Site-level environment, coordinates, traits, phylogeny
  base_sim <- sim_jsdm(n_sites = n_sites, n_species = n_species, n_covs = n_covs,
                       n_traits = n_traits, k_latent = k_latent, family = "binomial",
                       phylo_signal = phylo_signal, spatial_signal = spatial_signal,
                       spatial_cov_corr = spatial_cov_corr, zero_env = zero_env)
  coords <- base_sim$coords
  X_occ <- cbind(Intercept = 1, base_sim$X)
  Tr <- cbind(Intercept = 1, base_sim$traits)
  C_phylo <- base_sim$phylo
  beta_occ <- base_sim$truth$beta
  U_sp <- base_sim$truth$U
  V_sp <- base_sim$truth$V
  # Optional persistent species-specific waterbody random effects shared across years
  site_re_true <- if (site_re_sd > 0) {
    matrix(stats::rnorm(n_sites * n_species, 0, site_re_sd), n_sites, n_species)
  } else matrix(0, n_sites, n_species)

  # 2. Smooth species-specific interannual trends across n_years
  yr_sc <- seq(-1, 1, length.out = n_years)
  slope_yr <- stats::rnorm(n_species, mean = -0.15, sd = 0.45)
  trends_true <- outer(yr_sc, slope_yr) +
    matrix(stats::rnorm(n_years * n_species, sd = 0.12), n_years, n_species)
  trends_true <- sweep(trends_true, 2L, colMeans(trends_true), "-")

  # 3. True occupancy probability psi[site, year, species] and latent presence z
  eta_occ_3d <- array(0, dim = c(n_sites, n_years, n_species))
  base_occ <- X_occ %*% beta_occ + (if (k_latent > 0L) tcrossprod(U_sp, V_sp) else 0) + site_re_true
  for (t in seq_len(n_years)) {
    eta_occ_3d[, t, ] <- base_occ + rep(trends_true[t, ], each = n_sites)
  }
  psi_true <- stats::plogis(eta_occ_3d)
  z_true <- array(stats::rbinom(length(psi_true), 1L, as.numeric(psi_true)),
                  dim = dim(psi_true))

  # 4. Simulate opportunistic visits (biased toward richer/later years & varied observers)
  site_w <- exp(stats::rnorm(n_sites, 0, 0.5))
  obs_w  <- exp(stats::rnorm(n_observers, 0, 0.6))
  yr_w   <- seq(0.6, 1.5, length.out = n_years)
  v_site <- sample.int(n_sites, n_visits, replace = TRUE, prob = site_w)
  v_year <- sample.int(n_years, n_visits, replace = TRUE, prob = yr_w)
  # Concentrate visits in the main active season (weeks 15..42) plus tails
  wk_prob <- stats::dnorm(seq_len(52L), mean = 28, sd = 8) + 0.005
  v_week <- sample.int(52L, n_visits, replace = TRUE, prob = wk_prob)
  v_obs  <- sample.int(n_observers, n_visits, replace = TRUE, prob = obs_w)

  # Sort by (site, year, week, observer)
  ord <- order(v_site, v_year, v_week, v_obs)
  v_site <- v_site[ord]; v_year <- v_year[ord]; v_week <- v_week[ord]; v_obs <- v_obs[ord]

  # Detection covariates: Intercept + effort proxy (short/long checklist)
  effort <- stats::rnorm(n_visits)
  X_det <- cbind(Intercept = 1, effort = effort)
  beta_det <- rbind(
    Intercept = stats::rnorm(n_species, mean = mean_det_logit, sd = 0.5),
    effort    = stats::rnorm(n_species, mean = 0.7, sd = 0.25)
  )
  colnames(beta_det) <- sp_names

  # Species-specific seasonal phenology (smooth cyclic curve over 52 weeks)
  wk_ang <- 2 * pi * (seq_len(52L) - 1) / 52
  peak_ang <- stats::runif(n_species, 2 * pi * 18 / 52, 2 * pi * 38 / 52)
  phen_true <- sapply(seq_len(n_species), function(j) {
    v <- 1.6 * cos(wk_ang - peak_ang[j]) - 0.6
    v - mean(v)
  })
  colnames(phen_true) <- sp_names

  # Observer x species latent detection factors
  if (k_obs > 0L) {
    U_obs <- scale(matrix(stats::rnorm(n_observers * k_obs), n_observers, k_obs))
    V_obs <- matrix(stats::rnorm(n_species * k_obs, sd = 0.7), n_species, k_obs)
    obs_eff <- tcrossprod(U_obs, V_obs)
  } else {
    U_obs <- matrix(0, n_observers, 0L); V_obs <- matrix(0, n_species, 0L)
    obs_eff <- matrix(0, n_observers, n_species)
  }

  eta_det <- X_det %*% beta_det + phen_true[v_week, , drop = FALSE] + obs_eff[v_obs, , drop = FALSE]
  p_true <- stats::plogis(eta_det)

  # Observed detection Y[v, j] ~ Bernoulli(p[v, j] * z[site[v], year[v], j])
  z_at_v <- matrix(0L, n_visits, n_species)
  for (j in seq_len(n_species)) z_at_v[, j] <- z_true[cbind(v_site, v_year, j)]
  Y_det <- matrix(stats::rbinom(n_visits * n_species, 1L, as.numeric(p_true * z_at_v)),
                  n_visits, n_species)
  colnames(Y_det) <- sp_names

  visit_meta <- data.frame(site = v_site, year = v_year, week = v_week, observer = v_obs)

  list(
    Y = Y_det,
    visit_meta = visit_meta,
    X_occ = base_sim$X,
    X_det = X_det[, -1L, drop = FALSE],
    traits = base_sim$traits,
    phylo = C_phylo,
    coords = coords,
    n_sites = n_sites,
    n_years = n_years,
    n_weeks = 52L,
    n_observers = n_observers,
    truth = list(
      beta_occ = beta_occ, G_occ = base_sim$truth$G, beta_det = beta_det,
      phylo_signal = phylo_signal, trends = trends_true,
      phenology = phen_true, U_spatial = U_sp, V_spatial = V_sp,
      R_sp = base_sim$truth$R_sp, U_obs = U_obs, V_obs = V_obs,
      psi = psi_true, z = z_true, p = p_true,
      k_spatial = k_latent, k_obs = k_obs
    )
  )
}
