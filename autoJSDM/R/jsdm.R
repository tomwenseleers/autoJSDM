#' @useDynLib autoJSDM, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

# Matrix-dim-preserving clamp
.clamp <- function(x, lo, hi) pmax(pmin(x, hi), lo)

# Fisher-calibrated rank-selection penalty matching autoGMF (prediction, support, bic)
.jsdm_rank_price <- function(S_energy, m_eff, p_eff,
                             ic = c("prediction", "support", "bic"),
                             alpha = 0.05, n_eff = NULL) {
  ic <- match.arg(ic)
  a <- max(1.0, as.numeric(m_eff))
  b <- max(1.0, as.numeric(p_eff))
  if (ic == "prediction") {
    t_val <- max(2 * sqrt(a * b), S_energy - a - b)
    x0 <- 0.5 * (t_val + sqrt(max(0, t_val^2 - 4 * a * b)))
    return(2 * (a + b + 2 * a * b / max(x0, 1e-8)))
  }
  if (ic == "support") {
    return((sqrt(a) + sqrt(b) + sqrt(2 * log(1 / alpha)))^2)
  }
  if (is.null(n_eff)) n_eff <- a * b
  (a + b - 1) * log(max(2, n_eff))
}

# Parse family specification into compiled C++ fam_id
.parse_jsdm_family <- function(family) {
  if (is.character(family)) {
    key <- tolower(family[1L])
    if (key %in% c("binomial", "bernoulli", "logit")) {
      return(list(id = 1L, name = "binomial", link = "logit", theta = 1.0,
                  linkinv = stats::plogis))
    }
    if (key == "poisson") {
      return(list(id = 2L, name = "poisson", link = "log", theta = 1.0,
                  linkinv = exp))
    }
    if (key %in% c("nb", "nb2", "negative.binomial", "negbin")) {
      return(list(id = 3L, name = "nb", link = "log", theta = 2.0,
                  linkinv = exp, auto_theta = TRUE))
    }
    if (key == "gaussian") {
      return(list(id = 0L, name = "gaussian", link = "identity", theta = 1.0,
                  linkinv = identity))
    }
    if (key == "gamma") {
      return(list(id = 4L, name = "gamma", link = "log", theta = 1.0,
                  linkinv = exp))
    }
    stop("Unsupported family: ", family)
  }
  if (inherits(family, "family")) {
    nm <- tolower(family$family)
    if (nm %in% c("binomial", "quasibinomial")) return(.parse_jsdm_family("binomial"))
    if (nm %in% c("poisson", "quasipoisson")) return(.parse_jsdm_family("poisson"))
    if (grepl("^negative binomial", nm)) {
      th <- tryCatch(get(".Theta", envir = environment(family$variance), inherits = FALSE),
                     error = function(e) 2.0)
      return(list(id = 3L, name = "nb", link = "log", theta = as.numeric(th),
                  linkinv = exp, auto_theta = FALSE))
    }
    if (nm == "gaussian") return(.parse_jsdm_family("gaussian"))
    if (nm == "gamma") return(.parse_jsdm_family("gamma"))
  }
  stop("Supply family as 'binomial', 'poisson', 'nb', 'gaussian', 'gamma', or a stats::family object.")
}

# Build intercept-padded design matrix cleanly
.prep_design <- function(X, n, prefix = "x") {
  if (is.null(X)) {
    M <- matrix(1.0, n, 1L)
    colnames(M) <- "Intercept"
    return(M)
  }
  M <- as.matrix(X)
  storage.mode(M) <- "double"
  stopifnot(nrow(M) == n)
  if (is.null(colnames(M))) colnames(M) <- paste0(prefix, seq_len(ncol(M)))
  has_int <- any(apply(M, 2L, function(col) all(abs(col - 1) < 1e-10)))
  if (!has_int) M <- cbind(Intercept = 1.0, M)
  M
}

# Canonicalise latent factor pair (U, V) so U has unit-RMS columns sorted descending
.canon_uv <- function(U, V) {
  K <- ncol(U)
  if (K == 0L) return(list(U = U, V = V, d = numeric(0)))
  qU <- qr(U); R_U <- qr.R(qU); Q_U <- qr.Q(qU)
  qV <- qr(V); R_V <- qr.R(qV); Q_V <- qr.Q(qV)
  sv <- svd(R_U %*% t(R_V))
  keep <- which(sv$d > 1e-10)
  if (!length(keep)) {
    return(list(U = matrix(0, nrow(U), 0L), V = matrix(0, nrow(V), 0L), d = numeric(0)))
  }
  Un <- Q_U %*% sv$u[, keep, drop = FALSE]
  Vn <- Q_V %*% sv$v[, keep, drop = FALSE]
  dn <- sv$d[keep]
  rms <- sqrt(pmax(1e-12, colMeans(Un^2)))
  Un <- sweep(Un, 2L, rms, "/")
  Vn <- sweep(Vn, 2L, dn * rms, "*")
  for (j in seq_along(keep)) {
    sgn <- sign(Vn[which.max(abs(Vn[, j])), j])
    if (sgn < 0) { Un[, j] <- -Un[, j]; Vn[, j] <- -Vn[, j] }
  }
  list(U = Un, V = Vn, d = dn)
}

#' Prepare Opportunistic Checklist Data for Site-Occupancy JSDM
#'
#' Organises visit-level species detection checklists into contiguous
#' \code{(site, year)} visit blocks required by \code{\link{occ_jsdm}} and
#' \code{\link{jsdm}}, and also accepts a pre-built \code{datalist} from
#' Fajgenblat et al. (2025) directly.
#'
#' @param Y Binary visit-by-species detection matrix (\code{N_visits x S}),
#'   or a pre-built \code{datalist} list containing \code{Y}, \code{site},
#'   \code{year}, \code{any_seen}, \code{start_visitid}, \code{end_visitid}.
#' @param site Integer or factor site index per visit (length \code{N_visits}).
#' @param year Integer or factor year index per visit (length \code{N_visits};
#'   defaults to all \code{1L} for single-season occupancy).
#' @param week Optional integer seasonal week/day index per visit (for cyclic
#'   phenology splines).
#' @param observer Optional integer or factor observer ID per visit (for
#'   observer-species detection latent factors).
#' @param X_occ Optional site-level environmental matrix (\code{N_sites x P_occ}).
#' @param X_det Optional visit-level detection covariate matrix
#'   (\code{N_visits x P_det}, e.g., list length).
#' @param traits Optional species trait matrix (\code{S x Q} or \code{Q x S}).
#' @param phylo Optional \code{ape::phylo} tree or \code{S x S} phylogenetic
#'   correlation matrix.
#' @param coords Optional site coordinates (\code{N_sites x 2}).
#' @param n_sites Optional total number of sites (if greater than visited sites).
#' @param n_years Optional total number of years.
#' @param n_weeks Optional cycle length for \code{week} (default \code{max(week)}).
#' @param n_observers Optional total number of observers.
#' @return An object of class \code{"autoJSDM_data"}.
#' @export
prep_opportunistic_data <- function(Y, site = NULL, year = NULL, week = NULL,
                                    observer = NULL, X_occ = NULL, X_det = NULL,
                                    traits = NULL, phylo = NULL, coords = NULL,
                                    n_sites = NULL, n_years = NULL,
                                    n_weeks = NULL, n_observers = NULL) {
  if (is.list(Y) && !is.data.frame(Y) && !is.null(Y$Y) && !is.null(Y$any_seen)) {
    dl <- Y
    Y_mat <- as.matrix(dl$Y); storage.mode(Y_mat) <- "double"
    if (is.null(colnames(Y_mat))) colnames(Y_mat) <- sprintf("Sp%02d", seq_len(ncol(Y_mat)))
    seen <- as.matrix(dl$any_seen); storage.mode(seen) <- "integer"
    vu <- if (!is.null(dl$visited_units)) as.integer(dl$visited_units) else seq_len(nrow(seen))
    site_u <- as.integer(dl$site)[if (length(dl$site) == nrow(seen)) seq_len(nrow(seen)) else vu]
    year_u <- as.integer(dl$year)[if (length(dl$year) == nrow(seen)) seq_len(nrow(seen)) else vu]
    st_v <- as.integer(dl$start_visitid)[if (length(dl$start_visitid) == nrow(seen)) seq_len(nrow(seen)) else vu]
    en_v <- as.integer(dl$end_visitid)[if (length(dl$end_visitid) == nrow(seen)) seq_len(nrow(seen)) else vu]
    if (nrow(seen) != length(vu)) seen <- seen[vu, , drop = FALSE]
    n_s <- as.integer(dl$N_sites)
    n_y <- as.integer(dl$N_years)
    n_w <- if (!is.null(dl$N_weeks)) as.integer(dl$N_weeks) else max(dl$week)
    n_o <- if (!is.null(dl$N_observers)) as.integer(dl$N_observers) else max(dl$observer)
    Tr <- if (!is.null(dl$Tr)) {
      tm <- as.matrix(dl$Tr); if (nrow(tm) == ncol(Y_mat)) tm else t(tm)
    } else NULL
    return(structure(list(
      Y = Y_mat, any_seen = seen,
      unit_site = site_u, unit_year = year_u,
      start_v = st_v, end_v = en_v,
      n_visits_unit = en_v - st_v + 1L,
      visit_week = as.integer(dl$week),
      visit_observer = as.integer(dl$observer),
      X_occ = if (!is.null(dl$occupancy_X)) .prep_design(dl$occupancy_X, n_s, "env") else .prep_design(NULL, n_s),
      X_det = if (!is.null(dl$detection_X)) .prep_design(dl$detection_X, nrow(Y_mat), "det") else .prep_design(NULL, nrow(Y_mat)),
      traits = Tr,
      phylo = if (!is.null(dl$C)) phylo_cor_matrix(dl$C, colnames(Y_mat)) else NULL,
      coords = coords,
      phenology_bf = dl$phenology_bf,
      n_sites = n_s, n_years = n_y, n_weeks = n_w, n_observers = n_o,
      n_units = nrow(seen), n_visits = nrow(Y_mat), n_species = ncol(Y_mat),
      species = colnames(Y_mat)
    ), class = "autoJSDM_data"))
  }

  Y_mat <- as.matrix(Y); storage.mode(Y_mat) <- "double"
  V <- nrow(Y_mat); S <- ncol(Y_mat)
  if (is.null(colnames(Y_mat))) colnames(Y_mat) <- sprintf("Sp%02d", seq_len(S))
  stopifnot(!is.null(site), length(site) == V)
  if (is.numeric(site) && all(site >= 1 & site == floor(site))) {
    site_i <- as.integer(site)
  } else if (!is.null(X_occ) && !is.null(rownames(X_occ)) && all(as.character(site) %in% rownames(X_occ))) {
    site_i <- match(as.character(site), rownames(X_occ))
  } else {
    site_i <- as.integer(as.factor(site))
  }
  if (is.null(year)) {
    year_i <- rep(1L, V)
  } else if (is.numeric(year) && all(year == floor(year))) {
    yr_int <- as.integer(year)
    if (min(yr_int) >= 1L && (is.null(n_years) && max(yr_int) <= 500L || (!is.null(n_years) && max(yr_int) <= n_years))) {
      year_i <- yr_int
    } else {
      year_i <- yr_int - min(yr_int) + 1L
    }
  } else {
    year_i <- as.integer(as.factor(year))
  }
  week_i <- if (is.null(week)) NULL else as.integer(week)
  if (is.null(observer)) {
    obs_i <- NULL
  } else if (is.numeric(observer) && all(observer >= 1 & observer == floor(observer))) {
    obs_i <- as.integer(observer)
  } else {
    obs_i <- as.integer(as.factor(observer))
  }

  n_s <- if (is.null(n_sites)) max(site_i) else as.integer(n_sites)
  n_y <- if (is.null(n_years)) max(year_i) else as.integer(n_years)
  n_w <- if (is.null(week_i)) 0L else if (is.null(n_weeks)) max(week_i) else as.integer(n_weeks)
  n_o <- if (is.null(obs_i)) 0L else if (is.null(n_observers)) max(obs_i) else as.integer(n_observers)

  ord <- order(site_i, year_i)
  Y_mat <- Y_mat[ord, , drop = FALSE]
  site_i <- site_i[ord]; year_i <- year_i[ord]
  if (!is.null(week_i)) week_i <- week_i[ord]
  if (!is.null(obs_i)) obs_i <- obs_i[ord]
  Xd <- if (is.null(X_det)) .prep_design(NULL, V) else .prep_design(as.matrix(X_det)[ord, , drop = FALSE], V, "det")
  Xo <- .prep_design(X_occ, n_s, "env")

  unit_key <- (site_i - 1L) * n_y + year_i
  chg <- c(TRUE, unit_key[-1L] != unit_key[-V])
  st_v <- which(chg)
  en_v <- c(st_v[-1L] - 1L, V)
  U <- length(st_v)
  unit_site <- site_i[st_v]
  unit_year <- year_i[st_v]

  unit_id_per_visit <- rep.int(seq_len(U), en_v - st_v + 1L)
  Y_zero <- Y_mat; Y_zero[!is.finite(Y_zero)] <- 0
  seen_sum <- rowsum(Y_zero, unit_id_per_visit, reorder = FALSE)
  any_seen <- matrix(as.integer(seen_sum > 0), nrow = U, ncol = S)
  colnames(any_seen) <- colnames(Y_mat)

  Tr <- if (!is.null(traits)) {
    tm <- as.matrix(traits); storage.mode(tm) <- "double"
    if (nrow(tm) != S && ncol(tm) == S) tm <- t(tm)
    stopifnot(nrow(tm) == S)
    has_i <- any(apply(tm, 2L, function(col) all(abs(col - 1) < 1e-10)))
    if (!has_i) tm <- cbind(Intercept = 1.0, tm)
    if (is.null(colnames(tm))) colnames(tm) <- c("Intercept", paste0("trait", seq_len(ncol(tm) - 1L)))
    rownames(tm) <- colnames(Y_mat)
    tm
  } else NULL

  C_ph <- if (!is.null(phylo)) phylo_cor_matrix(phylo, colnames(Y_mat)) else NULL

  structure(list(
    Y = Y_mat, any_seen = any_seen,
    unit_site = unit_site, unit_year = unit_year,
    start_v = st_v, end_v = en_v,
    n_visits_unit = en_v - st_v + 1L,
    visit_week = week_i, visit_observer = obs_i,
    X_occ = Xo, X_det = Xd,
    traits = Tr, phylo = C_ph, coords = coords,
    phenology_bf = NULL,
    n_sites = n_s, n_years = n_y, n_weeks = n_w, n_observers = n_o,
    n_units = U, n_visits = V, n_species = S,
    species = colnames(Y_mat)
  ), class = "autoJSDM_data")
}

#' Unified Generalised & Opportunistic Joint Species Distribution Modelling
#'
#' Fit either a **standard (perfect-detection) JSDM** (Bernoulli-logit,
#' Poisson-log, Negative Binomial NB2, Gaussian, or Gamma with native missing
#' values) or a **spatiotemporal site-occupancy JSDM** for opportunistically
#' collected citizen-science checklists.
#'
#' Site-occupancy mode integrates out both latent site-year presence
#' \eqn{z_{u,j}} (analytically) and persistent species-specific site/waterbody
#' random effects \eqn{r_{s,j} \sim \mathcal{N}(0, \sigma_{w,j}^2)} (via exact
#' 9-point Gauss--Hermite quadrature), optimises the exact waterbody-marginalized
#' penalized log-likelihood to tight convergence via compiled C++17 OpenMP
#' L-BFGS with outer REML hyperparameter updates (spatial B-spline smoothness /
#' length-scales, loading precisions, and phylogenetic meta-regression trait
#' pooling using exact data-only marginalized variances), and computes
#' calibrated frequentist confidence intervals using exact joint GH + Louis
#' observed information with spatial-confounding Schur complements and
#' site-clustered Huber--White sandwich covariance.
#'
#' @param Y Either an \code{N_sites x S} community matrix (standard JSDM), an
#'   \code{N_visits x S} binary visit-by-species checklist matrix (when
#'   \code{site} is supplied), or an \code{"autoJSDM_data"} / Fajgenblat et al.
#'   \code{datalist} object.
#' @param X,X_occ Optional site-level environmental covariate matrix
#'   (\code{N_sites x P}).
#' @param family Distribution for standard JSDM: \code{"binomial"} (default),
#'   \code{"poisson"}, \code{"nb"}, \code{"gaussian"}, \code{"gamma"}, or a
#'   \code{stats::family} object. Site-occupancy mode always uses Bernoulli-logit
#'   for both occupancy and detection.
#' @param traits Optional species trait matrix (\code{S x Q}) for fourth-corner
#'   trait-environment partial pooling across species.
#' @param phylo Optional \code{ape::phylo} tree or \code{S x S} phylogenetic
#'   correlation matrix for phylogenetic partial pooling and Pagel's \eqn{\rho}.
#' @param coords Optional \code{N_sites x 2} spatial coordinates for REML-tuned
#'   B-spline projected spatial (and spatiotemporal) smooth latent factors.
#' @param site Optional visit-level site index triggering site-occupancy mode.
#' @param year Optional visit-level year index (site-occupancy mode).
#' @param week Optional visit-level seasonal week/day index for cyclic phenology
#'   splines (site-occupancy mode).
#' @param observer Optional visit-level observer ID for observer-species
#'   detection latent factors (site-occupancy mode).
#' @param X_det Optional visit-level detection covariates (e.g., list length).
#' @param ic Automatic latent-dimension selection criterion: \code{"prediction"}
#'   (default; Gavish--Donoho / BBP risk), \code{"support"} (Gordon finite-sample
#'   operator-norm control at level \code{alpha}), or \code{"bic"}.
#' @param alpha Significance level for \code{ic = "support"} (default \code{0.05}).
#' @param max_rank Maximum spatial/site latent co-occurrence factors (default \code{8L}).
#' @param max_obs_rank Maximum observer-species detection factors (default \code{6L}).
#' @param max_st_rank Maximum spatiotemporal latent factors (default \code{0L}).
#' @param n_spatial_knots 1-D B-spline knot count per spatial axis (default \code{10L}).
#' @param n_phenology_knots Cyclic spline knots for phenology (default \code{10L}).
#' @param partial_pooling Logical; apply REML phylogenetic meta-regression trait
#'   + phylogeny partial pooling across species slopes (default \code{TRUE}).
#' @param spatial_smooth Logical; use REML-tuned 2-D B-spline projected spatial
#'   latent factors when \code{coords} is supplied (default \code{TRUE}).
#' @param temporal_trends Logical; fit smooth species-specific interannual trends
#'   when \code{n_years >= 2} (default \code{TRUE}).
#' @param site_re Logical; include persistent species-specific site/waterbody
#'   random effects \eqn{r_{s,j} \sim \mathcal{N}(0, \sigma_{w,j}^2)} integrated
#'   out by exact 9-point Gauss--Hermite quadrature in site-occupancy mode
#'   (default \code{TRUE} when \code{n_years >= 2}).
#' @param use_lbfgs Logical; refine occupancy models to full convergence using
#'   compiled C++17 OpenMP L-BFGS on the exact marginalized log-likelihood
#'   (default \code{TRUE}).
#' @param max_em Maximum warm-start EM iterations (default \code{10L}).
#' @param max_lbfgs Maximum L-BFGS iterations in the final polish (default \code{200L}).
#' @param n_outer_reml Number of outer REML hyperparameter update rounds
#'   (default \code{3L}).
#' @param tol Relative objective convergence tolerance (default \code{1e-6}).
#' @param ncores Number of OpenMP threads (default \code{max(1L, parallel::detectCores() \%/\% 2L)}).
#' @param verbose Logical; print progress updates (default \code{FALSE}).
#' @param ... Additional arguments passed to \code{\link{prep_opportunistic_data}}.
#' @return An object of class \code{"autoJSDM"}.
#' @examples
#' set.seed(1)
#' sim <- sim_jsdm(n_sites = 80, n_species = 15, k_latent = 2, family = "binomial")
#' fit <- jsdm(sim$Y, X = sim$X, traits = sim$traits, phylo = sim$phylo,
#'             coords = sim$coords, max_rank = 4, ncores = 1)
#' fit
#' head(confint(fit))
#' @export
jsdm <- function(Y, X = NULL, family = "binomial",
                 traits = NULL, phylo = NULL, coords = NULL,
                 site = NULL, year = NULL, week = NULL, observer = NULL,
                 X_det = NULL,
                 ic = c("prediction", "support", "bic"), alpha = 0.05,
                 max_rank = 8L, max_obs_rank = 6L, max_st_rank = 0L,
                 n_spatial_knots = 10L, n_phenology_knots = 10L,
                 partial_pooling = TRUE, spatial_smooth = TRUE,
                 temporal_trends = TRUE, site_re = NULL,
                 use_lbfgs = TRUE, max_em = 10L, max_lbfgs = 200L,
                 n_outer_reml = 3L, tol = 1e-6, ncores = NULL,
                 verbose = FALSE, ...) {
  ic <- match.arg(ic)
  if (is.null(ncores)) ncores <- max(1L, parallel::detectCores(logical = TRUE) %/% 2L)
  ncores <- max(1L, as.integer(ncores))

  is_occ <- inherits(Y, "autoJSDM_data") || !is.null(site) ||
    (is.list(Y) && !is.data.frame(Y) && !is.null(Y$any_seen))

  if (is_occ) {
    dat <- if (inherits(Y, "autoJSDM_data")) Y else {
      prep_opportunistic_data(Y = Y, site = site, year = year, week = week,
                              observer = observer, X_occ = X, X_det = X_det,
                              traits = traits, phylo = phylo, coords = coords, ...)
    }
    use_re <- if (is.null(site_re)) (dat$n_years >= 2L) else isTRUE(site_re)
    return(.fit_jsdm_occupancy(
      dat = dat, ic = ic, alpha = alpha,
      max_spatial_rank = as.integer(max_rank),
      max_obs_rank = as.integer(max_obs_rank),
      max_st_rank = as.integer(max_st_rank),
      n_spatial_knots = as.integer(n_spatial_knots),
      n_phenology_knots = as.integer(n_phenology_knots),
      partial_pooling = isTRUE(partial_pooling),
      spatial_smooth = isTRUE(spatial_smooth),
      temporal_trends = isTRUE(temporal_trends),
      site_re = use_re,
      use_lbfgs = isTRUE(use_lbfgs),
      max_em = as.integer(max_em),
      max_lbfgs = as.integer(max_lbfgs),
      n_outer_reml = max(1L, as.integer(n_outer_reml)),
      tol = tol, ncores = ncores, verbose = isTRUE(verbose)
    ))
  }

  .fit_jsdm_standard(
    Y = Y, X = X, family = family, traits = traits, phylo = phylo,
    coords = coords, ic = ic, alpha = alpha, max_rank = as.integer(max_rank),
    n_spatial_knots = as.integer(n_spatial_knots),
    partial_pooling = isTRUE(partial_pooling),
    spatial_smooth = isTRUE(spatial_smooth),
    tol = tol, ncores = ncores, verbose = isTRUE(verbose)
  )
}

#' @rdname jsdm
#' @export
occ_jsdm <- function(Y, site = NULL, year = NULL, week = NULL, observer = NULL,
                     X_occ = NULL, X_det = NULL, traits = NULL, phylo = NULL,
                     coords = NULL, ic = c("prediction", "support", "bic"),
                     alpha = 0.05, max_rank = 8L, max_obs_rank = 6L,
                     max_st_rank = 0L, n_spatial_knots = 10L,
                     n_phenology_knots = 10L, partial_pooling = TRUE,
                     spatial_smooth = TRUE, temporal_trends = TRUE,
                     site_re = NULL, use_lbfgs = TRUE, max_em = 10L,
                     max_lbfgs = 200L, n_outer_reml = 3L, tol = 1e-6,
                     ncores = NULL, verbose = FALSE, ...) {
  jsdm(Y = Y, X = X_occ, family = "binomial", traits = traits, phylo = phylo,
       coords = coords, site = site, year = year, week = week,
       observer = observer, X_det = X_det, ic = ic, alpha = alpha,
       max_rank = max_rank, max_obs_rank = max_obs_rank,
       max_st_rank = max_st_rank, n_spatial_knots = n_spatial_knots,
       n_phenology_knots = n_phenology_knots, partial_pooling = partial_pooling,
       spatial_smooth = spatial_smooth, temporal_trends = temporal_trends,
       site_re = site_re, use_lbfgs = use_lbfgs, max_em = max_em,
       max_lbfgs = max_lbfgs, n_outer_reml = n_outer_reml, tol = tol,
       ncores = ncores, verbose = verbose, ...)
}

# ===========================================================================
# Mode 1: Standard (Perfect-Detection) Generalised JSDM
# ===========================================================================
.fit_jsdm_standard <- function(Y, X, family, traits, phylo, coords,
                               ic, alpha, max_rank, n_spatial_knots,
                               partial_pooling, spatial_smooth, tol,
                               ncores, verbose) {
  t0 <- proc.time()[3]
  fam <- .parse_jsdm_family(family)
  Y_mat <- as.matrix(Y); storage.mode(Y_mat) <- "double"
  N <- nrow(Y_mat); S <- ncol(Y_mat)
  if (is.null(colnames(Y_mat))) colnames(Y_mat) <- sprintf("Sp%02d", seq_len(S))
  if (is.null(rownames(Y_mat))) rownames(Y_mat) <- sprintf("Site%03d", seq_len(N))
  sp_names <- colnames(Y_mat)
  obs_mask <- is.finite(Y_mat)
  W_mat <- matrix(as.numeric(obs_mask), N, S)
  Y_clean <- Y_mat; Y_clean[!obs_mask] <- 0.0

  Xo <- .prep_design(X, N, "env")
  P <- ncol(Xo)

  Tr <- if (!is.null(traits)) {
    tm <- as.matrix(traits); storage.mode(tm) <- "double"
    if (nrow(tm) != S && ncol(tm) == S) tm <- t(tm)
    stopifnot(nrow(tm) == S)
    has_i <- any(apply(tm, 2L, function(col) all(abs(col - 1) < 1e-10)))
    if (!has_i) tm <- cbind(Intercept = 1.0, tm)
    if (is.null(colnames(tm))) colnames(tm) <- c("Intercept", paste0("trait", seq_len(ncol(tm) - 1L)))
    rownames(tm) <- sp_names
    tm
  } else NULL
  C_ph <- if (!is.null(phylo)) phylo_cor_matrix(phylo, sp_names) else NULL

  sp_basis <- if (!is.null(coords) && spatial_smooth && N >= 12L) {
    make_spatial_basis(coords, n_knots_1d = min(n_spatial_knots, max(4L, floor(sqrt(N / 2)))))
  } else NULL

  eval_ll <- function(eta, th = fam$theta) {
    idx <- which(obs_mask)
    yv <- Y_clean[idx]; ev <- pmax(-20, pmin(20, eta[idx]))
    if (fam$id == 1L) return(sum(yv * ev - log1p(exp(pmin(ev, 35)))))
    if (fam$id == 0L) return(-0.5 * sum((yv - ev)^2))
    if (fam$id == 2L) return(sum(yv * ev - exp(ev) - lgamma(yv + 1)))
    if (fam$id == 3L) {
      mu <- exp(ev)
      return(sum(lgamma(yv + th) - lgamma(th) - lgamma(yv + 1) + th * log(th) +
                   yv * ev - (yv + th) * log(th + mu)))
    }
    sum(-yv * exp(-ev) - ev)
  }

  B <- matrix(0, P, S, dimnames = list(colnames(Xo), sp_names))
  for (j in seq_len(S)) {
    yj <- Y_clean[obs_mask[, j], j]
    m <- mean(yj)
    B[1L, j] <- if (fam$id == 1L) stats::qlogis(max(0.01, min(0.99, m))) else
      if (fam$id %in% c(2L, 3L, 4L)) log(max(0.05, m)) else m
  }
  prior_mean <- matrix(0, P, S)
  prior_prec <- matrix(0.05, P, S); prior_prec[1L, ] <- 0.02
  S_zero <- matrix(0, 0L, 0L)
  off_zero <- matrix(0, N, S)

  # Step 1: Fit covariate baseline with REML meta-regression trait-phylogeny pooling
  eb_res <- NULL
  n_eb_outer <- if (partial_pooling && S >= 4L) 3L else 1L
  for (it in seq_len(n_eb_outer)) {
    fit_b <- penalised_glm_cols_cpp(Y_clean, W_mat, off_zero, Xo, B,
                                    prior_mean, prior_prec, S_zero, 0.0,
                                    fam$id, fam$theta, 5L, ncores)
    B <- fit_b$B
    if (partial_pooling && S >= 4L) {
      # Use data-only variance (zero prior precision) + PQL working de-shrink for unbiased REML
      c_tmp <- glm_schur_cov_cpp(Y_clean, W_mat, Xo, Xo %*% B, matrix(1e-4, P, S),
                                 S_zero, S_zero, numeric(0), rep(0, S),
                                 fam$id, fam$theta, ncores)
      eb_res <- .update_trait_phylo_eb(B, c_tmp$var_data,
                                       Tr = if (!is.null(Tr)) t(Tr) else NULL,
                                       C = C_ph, estimate_phylo = !is.null(C_ph),
                                       prior_mean_used = prior_mean,
                                       prior_prec_used = prior_prec)
      prior_mean <- eb_res$prior_mean
      prior_prec <- eb_res$prior_prec
    }
  }
  dimnames(B) <- list(colnames(Xo), sp_names)
  eta_base <- Xo %*% B

  if (isTRUE(fam$auto_theta) && fam$id == 3L) {
    opt_th <- stats::optimize(function(lt) eval_ll(eta_base, exp(lt)),
                              interval = c(log(0.2), log(50)), maximum = TRUE)
    fam$theta <- exp(opt_th$maximum)
  }
  phi <- if (fam$id == 0L) {
    max(1e-6, sum((Y_clean[obs_mask] - eta_base[obs_mask])^2) / max(1, sum(obs_mask) - P * S))
  } else 1.0

  W0 <- matrix(0, N, S)
  if (fam$id == 1L) {
    p0 <- stats::plogis(.clamp(eta_base, -15, 15))
    W0[] <- pmax(1e-6, p0 * (1 - p0)) * W_mat
  } else if (fam$id == 0L) {
    W0[] <- (1 / phi) * W_mat
  } else if (fam$id == 2L) {
    W0[] <- pmax(1e-6, exp(.clamp(eta_base, -15, 15))) * W_mat
  } else if (fam$id == 3L) {
    mu0 <- exp(.clamp(eta_base, -15, 15))
    W0[] <- pmax(1e-6, fam$theta * mu0 / (fam$theta + mu0)) * W_mat
  } else {
    W0[] <- W_mat
  }

  # Step 2: Forward-and-prune automatic latent factor selection
  U <- matrix(0, N, 0L); V <- matrix(0, S, 0L)
  eta_cur <- eta_base
  ll_cur <- eval_ll(eta_cur)
  grp_all <- seq_len(N)
  rank_trace <- data.frame(k = 0L, loglik = ll_cur, gain = 0, threshold = 0, accepted = TRUE)

  pen_lv <- if (fam$id == 1L) 0.05 else 0.01
  max_k <- max(0L, min(as.integer(max_rank), N - P - 1L, S - 1L))

  for (k_try in seq_len(max_k)) {
    mu_c <- fam$linkinv(.clamp(eta_cur, -15, 15))
    G_res <- if (fam$id == 3L) {
      fam$theta * (Y_clean - mu_c) / (fam$theta + mu_c)
    } else if (fam$id == 4L) {
      Y_clean / pmax(1e-8, mu_c) - 1
    } else {
      Y_clean - mu_c
    }
    G_res[!obs_mask] <- 0
    G_pre <- G_res / sqrt(pmax(W0, 0.05))
    sv <- svd(G_pre, nu = 1L, nv = 1L)
    u_new <- sv$u[, 1L] * sqrt(N) * 0.25
    v_new <- sv$v[, 1L] * sqrt(S) * 0.25

    U_cand <- cbind(U, u_new); V_cand <- cbind(V, v_new)
    eta_in <- eta_cur + tcrossprod(u_new, v_new)
    sw <- grouped_factor_sweep_cpp(Y_clean, W_mat, eta_in, U_cand, V_cand,
                                   grp_all, fam$id, fam$theta, pen_lv, pen_lv,
                                   cycles = 6L, ncores = ncores)
    lv_cand <- tcrossprod(sw$U, sw$V)
    fb <- penalised_glm_cols_cpp(Y_clean, W_mat, lv_cand, Xo, B,
                                 prior_mean, prior_prec, S_zero, 0.0,
                                 fam$id, fam$theta, 3L, ncores)
    eta_cand <- Xo %*% fb$B + lv_cand
    sw2 <- grouped_factor_sweep_cpp(Y_clean, W_mat, eta_cand, sw$U, sw$V,
                                    grp_all, fam$id, fam$theta, pen_lv, pen_lv,
                                    cycles = 4L, ncores = ncores)
    can <- .canon_uv(sw2$U, sw2$V)
    eta_cand <- Xo %*% fb$B + tcrossprod(can$U, can$V)
    ll_cand <- eval_ll(eta_cand)

    gain <- 2 * (ll_cand - ll_cur) / phi
    k_c <- ncol(can$U)
    u_last <- can$U[, k_c]; v_last <- can$V[, k_c]
    S_eng <- sum(W0 * outer(u_last^2, v_last^2))
    m_eff <- max(1, N - P)
    thr <- .jsdm_rank_price(S_eng, m_eff, S, ic = ic, alpha = alpha, n_eff = sum(obs_mask))

    acc <- is.finite(gain) && (gain > thr)
    rank_trace <- rbind(rank_trace, data.frame(k = k_try, loglik = ll_cand,
                                               gain = gain, threshold = thr, accepted = acc))
    if (!acc) break
    U <- can$U; V <- can$V; B <- fb$B; eta_cur <- eta_cand; ll_cur <- ll_cand
    if (fam$id == 0L) {
      phi <- max(1e-6, sum((Y_clean[obs_mask] - eta_cur[obs_mask])^2) / max(1, sum(obs_mask) - P * S - (N + S) * ncol(U)))
      W0[] <- (1 / phi) * W_mat
    }
  }

  # Step 3: Final joint polish + spatial decomposition of U
  k_hat <- ncol(U)
  hit_cap <- (max_k > 0L && k_hat == max_k && utils::tail(rank_trace$accepted, 1L))
  U_str <- NULL; U_unstr <- NULL; spatial_signal <- numeric(0); A_sp <- NULL; lam_sp <- numeric(0)
  if (k_hat > 0L) {
    for (pol in seq_len(2L)) {
      lv <- tcrossprod(U, V)
      fb <- penalised_glm_cols_cpp(Y_clean, W_mat, lv, Xo, B,
                                   prior_mean, prior_prec, S_zero, 0.0,
                                   fam$id, fam$theta, 4L, ncores)
      B <- fb$B
      sw <- grouped_factor_sweep_cpp(Y_clean, W_mat, Xo %*% B + lv, U, V,
                                     grp_all, fam$id, fam$theta, pen_lv, pen_lv,
                                     cycles = 5L, ncores = ncores)
      can <- .canon_uv(sw$U, sw$V)
      U <- can$U; V <- can$V
    }
    eta_cur <- Xo %*% B + tcrossprod(U, V)
    ll_cur <- eval_ll(eta_cur)

    if (!is.null(sp_basis)) {
      Bs <- sp_basis$B; Ss <- sp_basis$S
      BtB <- crossprod(Bs)
      A_sp <- matrix(0, ncol(Bs), k_hat)
      U_str <- matrix(0, N, k_hat)
      U_unstr <- matrix(0, N, k_hat)
      spatial_signal <- numeric(k_hat)
      lam_sp <- numeric(k_hat)
      lams <- 10^seq(-2, 3, length.out = 16L)
      for (d in seq_len(k_hat)) {
        ud <- U[, d]
        best_gcv <- Inf; best_a <- rep(0, ncol(Bs)); best_lm <- 1.0
        for (lm in lams) {
          ad <- solve(BtB + lm * Ss, crossprod(Bs, ud))
          fit_u <- as.numeric(Bs %*% ad)
          edf <- sum(diag(solve(BtB + lm * Ss, BtB)))
          gcv <- mean((ud - fit_u)^2) / max(1e-4, (1 - edf / N)^2)
          if (gcv < best_gcv) { best_gcv <- gcv; best_a <- ad; best_lm <- lm }
        }
        A_sp[, d] <- best_a
        lam_sp[d] <- best_lm
        U_str[, d] <- as.numeric(Bs %*% best_a)
        U_unstr[, d] <- ud - U_str[, d]
        spatial_signal[d] <- min(1, max(0, stats::var(U_str[, d]) / max(1e-12, stats::var(ud))))
      }
    }
  }
  dimnames(B) <- list(colnames(Xo), sp_names)
  if (k_hat > 0L) {
    colnames(U) <- colnames(V) <- paste0("LV", seq_len(k_hat))
    rownames(U) <- rownames(Y_mat); rownames(V) <- sp_names
  }

  # Step 4: Exact spatial-confounding Schur + unstructured-variance Laplace + sandwich SEs
  var_sp_sp <- if (k_hat > 0L && !is.null(sp_basis)) {
    # Prior spatial variance on B_sp coefficients per species: sum_d V[j,d]^2 / lam_sp[d]
    as.numeric(rowSums(sweep(V^2, 2L, pmax(0.05, lam_sp), "/")))
  } else rep(0, S)
  var_un_sp <- if (k_hat > 0L) {
    if (!is.null(sp_basis)) as.numeric(rowSums(sweep(V^2, 2L, pmax(0, 1 - spatial_signal), "*")))
    else as.numeric(rowSums(V^2))
  } else rep(0, S)
  Bs_ci <- if (!is.null(sp_basis)) sp_basis$B else S_zero
  Ss_ci <- if (!is.null(sp_basis)) sp_basis$S else S_zero

  # Final REML meta-regression update using unbiased data-only Schur variances
  if (partial_pooling && S >= 4L) {
    c0 <- glm_schur_cov_cpp(Y_clean, W_mat, Xo, eta_cur, matrix(1e-4, P, S),
                            Bs_ci, Ss_ci, var_sp_sp, var_un_sp,
                            fam$id, fam$theta, ncores)
    eb_res <- .update_trait_phylo_eb(B, c0$var_data * phi,
                                     Tr = if (!is.null(Tr)) t(Tr) else NULL,
                                     C = C_ph, estimate_phylo = !is.null(C_ph),
                                     prior_mean_used = prior_mean,
                                     prior_prec_used = prior_prec)
    prior_mean <- eb_res$prior_mean
    prior_prec <- eb_res$prior_prec
  }

  prec_for_ci <- if (partial_pooling) prior_prec else matrix(1e-5, P, S)
  ci_res <- glm_schur_cov_cpp(Y_clean, W_mat, Xo, eta_cur, prec_for_ci,
                              Bs_ci, Ss_ci, var_sp_sp, var_un_sp,
                              fam$id, fam$theta, ncores)
  ks_add <- if (partial_pooling && !is.null(eb_res)) eb_res$ks_var else matrix(0, P, S)
  se_obs <- sqrt(ci_res$se_obs^2 * phi + ks_add)
  se_sand <- sqrt(ci_res$se_sand^2 * phi + ks_add)
  dimnames(se_obs) <- dimnames(se_sand) <- dimnames(B)

  R_sp <- if (k_hat > 0L) {
    cov_s <- tcrossprod(V)
    d_s <- sqrt(pmax(1e-12, diag(cov_s)))
    rmat <- cov_s / outer(d_s, d_s)
    diag(rmat) <- 1.0
    dimnames(rmat) <- list(sp_names, sp_names)
    rmat
  } else {
    rmat <- diag(1.0, S); dimnames(rmat) <- list(sp_names, sp_names); rmat
  }

  structure(list(
    mode = "standard",
    family = fam,
    ic = ic, alpha = alpha,
    n_sites = N, n_species = S, species = sp_names,
    beta = B, se_obs = se_obs, se_sand = se_sand,
    cov_obs = array(ci_res$cov_obs * phi, dim = c(P, P, S)),
    cov_sand = array(ci_res$cov_sand * phi, dim = c(P, P, S)),
    G = if (!is.null(eb_res)) eb_res$G else NULL,
    G_se = if (!is.null(eb_res)) eb_res$G_se else NULL,
    phylo_signal = if (!is.null(eb_res) && !is.null(C_ph)) eb_res$rho else NA_real_,
    k = k_hat, hit_spatial_cap = hit_cap, U = U, V = V,
    U_spatial_str = U_str, U_spatial_unstr = U_unstr,
    A_spatial = A_sp, lam_spatial = lam_sp, spatial_basis = sp_basis,
    spatial_signal = spatial_signal,
    R_sp = R_sp,
    eta = eta_cur, mu = fam$linkinv(.clamp(eta_cur, -20, 20)),
    loglik = ll_cur, dispersion = phi,
    rank_trace = rank_trace,
    X = Xo, traits = Tr, phylo = C_ph, coords = coords,
    ncores = ncores, elapsed = proc.time()[3] - t0
  ), class = "autoJSDM")
}

# ===========================================================================
# Mode 2: Opportunistic Spatiotemporal Site-Occupancy JSDM
#   Exact 9-point GH waterbody random effects + C++17 OpenMP L-BFGS +
#   REML length-scales & phylogenetic meta-regression + Joint Schur-Louis CIs
# ===========================================================================
.fit_jsdm_occupancy <- function(dat, ic, alpha, max_spatial_rank, max_obs_rank,
                                max_st_rank, n_spatial_knots, n_phenology_knots,
                                partial_pooling, spatial_smooth, temporal_trends,
                                site_re, use_lbfgs, max_em, max_lbfgs,
                                n_outer_reml, tol, ncores, verbose) {
  t0 <- proc.time()[3]
  U_n <- dat$n_units
  V_n <- dat$n_visits
  S <- dat$n_species
  n_sites <- dat$n_sites
  n_years <- dat$n_years
  n_obs <- dat$n_observers
  sp_names <- dat$species

  Y <- dat$Y
  any_seen <- dat$any_seen
  st_v <- dat$start_v
  en_v <- dat$end_v
  u_site <- dat$unit_site
  u_year <- dat$unit_year
  v_week <- dat$visit_week
  v_obs  <- dat$visit_observer
  vis_sites <- sort(unique(u_site))

  Xo_site <- dat$X_occ
  Po <- ncol(Xo_site)
  Xo_u <- Xo_site[u_site, , drop = FALSE]
  Xd <- dat$X_det
  Pd <- ncol(Xd)

  visit_unit <- rep.int(seq_len(U_n), dat$n_visits_unit)
  W_occ_ones <- matrix(1.0, 1L, 1L)
  S_zero <- matrix(0, 0L, 0L)
  empty_mat <- matrix(0, 0L, 0L)

  # Smooth interannual temporal basis
  use_time <- isTRUE(temporal_trends) && n_years >= 2L
  if (use_time) {
    tb_obj <- make_temporal_basis(seq_len(n_years))
    Bt_yr <- tb_obj$B
    Bt_u <- Bt_yr[u_year, , drop = FALSE]
    Kt <- ncol(Bt_yr)
    B_time <- matrix(0, Kt, S)
    lam_time <- rep(1.0, S)
  } else {
    tb_obj <- NULL; Bt_yr <- matrix(0, n_years, 0L); Bt_u <- NULL
    Kt <- 0L; B_time <- matrix(0, 0L, S); lam_time <- rep(1.0, S)
  }

  # Cyclic phenology basis
  use_phen <- !is.null(v_week) && dat$n_weeks >= 4L
  if (use_phen) {
    if (!is.null(dat$phenology_bf)) {
      Bp_wk <- as.matrix(dat$phenology_bf)
      Kp <- ncol(Bp_wk)
      D2 <- matrix(0, Kp, Kp)
      for (i in seq_len(Kp)) {
        D2[i, if (i == 1L) Kp else i - 1L] <- 1
        D2[i, i] <- -2
        D2[i, if (i == Kp) 1L else i + 1L] <- 1
      }
      Sp_pen <- crossprod(D2) + diag(0.05, Kp)
      phen_obj <- list(B = Bp_wk, S = Sp_pen, type = "cyclic")
    } else {
      phen_obj <- make_cyclic_basis(seq_len(dat$n_weeks),
                                    n_knots = min(n_phenology_knots, dat$n_weeks),
                                    range_x = c(1, dat$n_weeks))
    }
    Bp_wk <- phen_obj$B
    Bp_v <- Bp_wk[v_week, , drop = FALSE]
    Kp <- ncol(Bp_wk)
    B_phen <- matrix(0, Kp, S)
    phen_overall <- rep(0, Kp)
    lam_phen <- rep(1.5, S)
  } else {
    phen_obj <- NULL; Bp_wk <- matrix(0, max(1L, dat$n_weeks), 0L); Bp_v <- NULL
    Kp <- 0L; B_phen <- matrix(0, 0L, S); phen_overall <- numeric(0); lam_phen <- rep(1.0, S)
  }

  # Spatial 2-D B-spline basis (REML-tuned smoothness!)
  sp_basis <- if (!is.null(dat$coords) && spatial_smooth && n_sites >= 12L) {
    make_spatial_basis(dat$coords, n_knots_1d = min(n_spatial_knots, max(4L, floor(sqrt(n_sites / 2)))))
  } else NULL
  B_sp_site <- if (!is.null(sp_basis)) sp_basis$B else matrix(0, n_sites, 0L)
  B_sp_u <- if (!is.null(sp_basis)) sp_basis$B[u_site, , drop = FALSE] else NULL

  # Optional 3-D spatiotemporal B-spline basis
  st_basis <- if (!is.null(dat$coords) && max_st_rank > 0L && n_years >= 3L && n_sites >= 12L) {
    make_spatiotemporal_basis(dat$coords, seq_len(n_years),
                              n_knots_1d = min(5L, max(4L, n_spatial_knots %/% 2L)),
                              n_knots_time = min(4L, max(3L, n_years %/% 3L)))
  } else NULL
  B_st_u <- if (!is.null(st_basis)) .eval_st_units(st_basis, u_site, u_year) else matrix(0, U_n, 0L)

  # Smart intercept initialisation from empirical detection rates
  B_occ <- matrix(0, Po, S, dimnames = list(colnames(Xo_site), sp_names))
  B_det <- matrix(0, Pd, S, dimnames = list(colnames(Xd), sp_names))
  mean_v_per_u <- mean(dat$n_visits_unit)
  for (j in seq_len(S)) {
    frac_seen <- mean(any_seen[, j] > 0)
    psi_init <- min(0.92, max(0.05, sqrt(max(0.005, frac_seen))))
    p_cond <- if (sum(any_seen[, j] > 0) > 0) {
      u_pos <- which(any_seen[, j] > 0)
      v_pos <- which(visit_unit %in% u_pos)
      mean(Y[v_pos, j], na.rm = TRUE)
    } else 0.05
    p_init <- min(0.85, max(0.01, p_cond / max(1.0, 1.0 + 0.5 / mean_v_per_u)))
    B_occ[1L, j] <- stats::qlogis(psi_init)
    B_det[1L, j] <- stats::qlogis(p_init)
  }

  # Persistent waterbody random-effect SDs (integrated out via exact 9-pt GH quadrature!)
  use_re <- isTRUE(site_re) && n_years >= 2L && any(tabulate(u_site, n_sites) >= 2L)
  log_sigma_w <- if (use_re) rep(-0.5, S) else numeric(0)
  get_sigma_w <- function() if (use_re) exp(pmax(-4.5, pmin(2.0, log_sigma_w))) else rep(0.0, S)

  # Weak initial priors before REML meta-regression
  pm_occ <- matrix(0, Po, S); pp_occ <- matrix(0.10, Po, S); pp_occ[1L, ] <- 0.04
  pm_det <- matrix(0, Pd, S); pp_det <- matrix(0.10, Pd, S); pp_det[1L, ] <- 0.04
  eb_occ <- NULL; eb_det <- NULL

  # Latent factor containers
  U_obs <- matrix(0, max(1L, n_obs), 0L); V_obs <- matrix(0, S, 0L)
  U_sp  <- matrix(0, n_sites, 0L);        V_sp  <- matrix(0, S, 0L)
  A_sp  <- matrix(0, ncol(B_sp_site), 0L)
  A_st  <- matrix(0, ncol(B_st_u), 0L);   V_st  <- matrix(0, S, 0L)
  lam_sp <- numeric(0); pen_v_sp <- numeric(0)
  lam_st <- numeric(0); pen_v_st <- numeric(0)
  pen_u_obs <- numeric(0); pen_v_obs <- numeric(0)

  build_eta_occ <- function(Bo = B_occ, Bt = B_time, Us = U_sp, Vs = V_sp, Ast = A_st, Vst = V_st) {
    eo <- Xo_u %*% Bo
    if (use_time) eo <- eo + Bt_u %*% Bt
    if (ncol(Vs) > 0L) eo <- eo + Us[u_site, , drop = FALSE] %*% t(Vs)
    if (ncol(Vst) > 0L && ncol(B_st_u) > 0L) eo <- eo + (B_st_u %*% Ast) %*% t(Vst)
    eo
  }
  build_eta_det <- function(Bd = B_det, Bp = B_phen, Uo = U_obs, Vo = V_obs) {
    ed <- Xd %*% Bd
    if (use_phen) ed <- ed + Bp_v %*% Bp
    if (ncol(Vo) > 0L && !is.null(v_obs)) ed <- ed + Uo[v_obs, , drop = FALSE] %*% t(Vo)
    ed
  }
  eval_gh <- function(eo, ed, sw = get_sigma_w()) {
    occ_gh_eval_cpp(any_seen, Y, st_v, en_v, u_site, n_sites, eo, ed, sw, ncores = ncores)
  }

  # Helper for fast warm-start EM pass
  em_step <- function(glm_steps = 1L) {
    eo <- build_eta_occ()
    ed <- build_eta_det()
    acc <- occ_intercept_newton_cpp(
      any_seen, Y, st_v, en_v, eo, ed,
      B_occ[1L, ], B_det[1L, ],
      pm_occ[1L, ], pp_occ[1L, ], pm_det[1L, ], pp_det[1L, ],
      max_iter = 4L, ncores = ncores
    )
    B_occ[1L, ] <<- B_occ[1L, ] + acc$delta_occ
    B_det[1L, ] <<- B_det[1L, ] + acc$delta_det
    eo <- sweep(eo, 2L, acc$delta_occ, "+")
    ed <- sweep(ed, 2L, acc$delta_det, "+")

    est <- eval_gh(eo, ed)
    tau <- est$tau
    W_det <- tau[visit_unit, , drop = FALSE]

    off_occ <- eo - Xo_u %*% B_occ
    fo <- penalised_glm_cols_cpp(tau, W_occ_ones, off_occ, Xo_u, B_occ,
                                 pm_occ, pp_occ, S_zero, 0.0, 1L, 1.0,
                                 steps = glm_steps, ncores = ncores)
    B_occ <<- fo$B
    eo <- off_occ + Xo_u %*% B_occ

    if (use_time) {
      off_t <- eo - Bt_u %*% B_time
      ft <- penalised_glm_cols_cpp(tau, W_occ_ones, off_t, Bt_u, B_time,
                                   matrix(0, Kt, S), matrix(1e-4, Kt, S),
                                   tb_obj$S, lam_time, 1L, 1.0,
                                   steps = glm_steps, ncores = ncores)
      B_time <<- ft$B
      if (all(abs(rowSums(Bt_yr) - 1) < 1e-6)) {
        tr_mean <- colMeans(Bt_yr %*% B_time)
        B_time <<- sweep(B_time, 2L, tr_mean, "-")
        B_occ[1L, ] <<- B_occ[1L, ] + tr_mean
      }
      eo <- build_eta_occ()
    }

    off_det <- ed - Xd %*% B_det
    fd <- penalised_glm_cols_cpp(Y, W_det, off_det, Xd, B_det,
                                 pm_det, pp_det, S_zero, 0.0, 1L, 1.0,
                                 steps = glm_steps, ncores = ncores)
    B_det <<- fd$B
    ed <- off_det + Xd %*% B_det

    if (use_phen) {
      off_p <- ed - Bp_v %*% B_phen
      pm_p <- matrix(phen_overall, Kp, S)
      fp <- penalised_glm_cols_cpp(Y, W_det, off_p, Bp_v, B_phen,
                                   pm_p, matrix(1e-4, Kp, S),
                                   phen_obj$S, lam_phen, 1L, 1.0,
                                   steps = glm_steps, ncores = ncores)
      B_phen <<- fp$B
      if (all(abs(rowSums(Bp_wk) - 1) < 1e-6)) {
        ph_m <- colMeans(Bp_wk %*% B_phen)
        B_phen <<- sweep(B_phen, 2L, ph_m, "-")
        B_det[1L, ] <<- B_det[1L, ] + ph_m
      }
      phen_overall <<- rowMeans(B_phen)
      ed <- build_eta_det()
    }
    eval_gh(eo, ed)
  }

  # Helper to call compiled C++17 OpenMP L-BFGS cleanly on all active blocks
  run_lbfgs <- function(iters, rtol, gtol = 1e-4) {
    use_sp_basis <- !is.null(sp_basis) && ncol(A_sp) == ncol(V_sp) && ncol(V_sp) > 0L
    res_l <- occ_lbfgs_cpp(
      any_seen = any_seen, Y = Y, start_v = st_v, end_v = en_v,
      unit_site = u_site, unit_year = u_year,
      visit_week = if (use_phen) v_week else integer(0),
      visit_obs = if (!is.null(v_obs)) v_obs else integer(0),
      N_sites = n_sites, N_years = n_years,
      N_weeks = max(1L, dat$n_weeks), N_obs = max(1L, n_obs),
      X_occ_site = Xo_site, B_time_yr = Bt_yr,
      X_det = Xd, B_phen_wk = Bp_wk,
      B_sp_site = if (use_sp_basis) B_sp_site else matrix(0, n_sites, 0L),
      B_st_u = if (ncol(A_st) > 0L) B_st_u else matrix(0, U_n, 0L),
      B_occ0 = B_occ, B_time0 = B_time, B_det0 = B_det, B_phen0 = B_phen,
      log_sigma_w0 = log_sigma_w,
      A_sp0 = if (use_sp_basis) A_sp else matrix(0, 0L, 0L),
      V_sp0 = if (use_sp_basis) V_sp else matrix(0, S, 0L),
      A_st0 = if (ncol(A_st) > 0L) A_st else matrix(0, 0L, 0L),
      V_st0 = if (ncol(V_st) > 0L) V_st else matrix(0, S, 0L),
      U_obs0 = U_obs, V_obs0 = V_obs,
      pm_occ = pm_occ, pp_occ = pp_occ, pm_det = pm_det, pp_det = pp_det,
      S_time = if (use_time) tb_obj$S else S_zero, lam_time = lam_time,
      S_phen = if (use_phen) phen_obj$S else S_zero, lam_phen = lam_phen,
      phen_overall = if (use_phen) phen_overall else numeric(0),
      S_sp = if (use_sp_basis) sp_basis$S else S_zero,
      lam_sp = if (length(lam_sp)) lam_sp else 1.0,
      pen_v_sp = if (length(pen_v_sp)) pen_v_sp else 0.25,
      S_st = if (ncol(A_st) > 0L && !is.null(st_basis)) st_basis$S else S_zero,
      lam_st = if (length(lam_st)) lam_st else 1.0,
      pen_v_st = if (length(pen_v_st)) pen_v_st else 0.25,
      pen_u_obs = if (length(pen_u_obs)) pen_u_obs else 0.25,
      pen_v_obs = if (length(pen_v_obs)) pen_v_obs else 0.25,
      use_site_re = use_re, sw_prior_prec = 0.08,
      fix_env_slopes = FALSE, max_iter = iters, m_hist = 15L,
      rel_tol = rtol, grad_tol = gtol, ncores = ncores
    )
    B_occ <<- res_l$B_occ
    dimnames(B_occ) <<- list(colnames(Xo_site), sp_names)
    if (use_time) {
      B_time <<- res_l$B_time
      if (all(abs(rowSums(Bt_yr) - 1) < 1e-6)) {
        tm <- colMeans(Bt_yr %*% B_time)
        B_time <<- sweep(B_time, 2L, tm, "-")
        B_occ[1L, ] <<- B_occ[1L, ] + tm
      }
    }
    B_det <<- res_l$B_det
    dimnames(B_det) <<- list(colnames(Xd), sp_names)
    if (use_phen) {
      B_phen <<- res_l$B_phen
      if (all(abs(rowSums(Bp_wk) - 1) < 1e-6)) {
        pm <- colMeans(Bp_wk %*% B_phen)
        B_phen <<- sweep(B_phen, 2L, pm, "-")
        B_det[1L, ] <<- B_det[1L, ] + pm
      }
      phen_overall <<- rowMeans(B_phen)
    }
    if (use_re) log_sigma_w <<- res_l$log_sigma_w
    if (use_sp_basis) {
      A_sp <<- res_l$A_sp
      V_sp <<- res_l$V_sp
      U_sp <<- B_sp_site %*% A_sp
    }
    if (ncol(A_st) > 0L) { A_st <<- res_l$A_st; V_st <<- res_l$V_st }
    if (ncol(V_obs) > 0L) { U_obs <<- res_l$U_obs; V_obs <<- res_l$V_obs }
    res_l
  }

  # ---- STAGE 1: Fast Warm-Start Baseline (EM + Quick Marginalized L-BFGS) ----
  n_warm <- max(3L, min(6L, max_em))
  ll_trace <- numeric(0)
  for (it in seq_len(n_warm)) {
    res <- em_step(glm_steps = if (it <= 2L) 2L else 1L)
    ll_trace <- c(ll_trace, res$total_loglik)
    if (verbose) message(sprintf("  [Warm EM %2d] marg_loglik = %.2f", it, res$total_loglik))
  }
  if (use_lbfgs) {
    lb1 <- run_lbfgs(iters = min(80L, max(40L, max_lbfgs %/% 2L)), rtol = 1e-6)
    ll_trace <- c(ll_trace, lb1$trace[-1L])
    if (verbose) message(sprintf("  [Baseline L-BFGS %d iters] marg_loglik = %.2f | grad_inf = %.2e | mean sigma_w = %.3f",
                                 lb1$iters, lb1$loglik, lb1$grad_inf, mean(get_sigma_w())))
  }
  est_cur <- eval_gh(build_eta_occ(), build_eta_det())
  ll_cur <- est_cur$total_loglik
  tau_cur <- est_cur$tau

  # ---- STAGE 2: Automatic Rank Selection for Observer x Species Latent Factors ----
  obs_rank_trace <- data.frame(k = 0L, loglik = ll_cur, gain = 0, threshold = 0, accepted = TRUE)
  hit_obs_cap <- FALSE
  if (!is.null(v_obs) && n_obs >= 4L && max_obs_rank > 0L) {
    max_ko <- min(as.integer(max_obs_rank), n_obs - 2L, S - 1L)
    W_det <- tau_cur[visit_unit, , drop = FALSE]
    ed_base <- build_eta_det()
    p0_det <- stats::plogis(.clamp(ed_base, -15, 15))
    W0_obs <- rowsum(W_det * pmax(1e-6, p0_det * (1 - p0_det)), v_obs, reorder = FALSE)
    W0_obs_full <- matrix(0, n_obs, S)
    W0_obs_full[as.integer(rownames(W0_obs)), ] <- W0_obs
    n_obs_eff <- sum(rowSums(W0_obs_full) > 1e-4)

    for (ko in seq_len(max_ko)) {
      ed_c <- build_eta_det()
      pc <- stats::plogis(.clamp(ed_c, -15, 15))
      res_v <- W_det * (Y - pc); res_v[!is.finite(res_v)] <- 0
      G_obs <- matrix(0, n_obs, S)
      rs <- rowsum(res_v, v_obs, reorder = FALSE)
      G_obs[as.integer(rownames(rs)), ] <- rs
      G_pre <- G_obs / sqrt(pmax(W0_obs_full, 0.25))
      sv <- svd(G_pre, nu = 1L, nv = 1L)
      u_new <- sv$u[, 1L] * sqrt(max(1, n_obs_eff)) * 0.25
      v_new <- sv$v[, 1L] * sqrt(S) * 0.25

      Uo_c <- cbind(U_obs, u_new); Vo_c <- cbind(V_obs, v_new)
      ed_in <- ed_c + u_new[v_obs] %o% v_new
      sw <- grouped_factor_sweep_cpp(Y, W_det, ed_in, Uo_c, Vo_c, v_obs,
                                     1L, 1.0, 0.25, 0.25, cycles = 4L, ncores = ncores)
      can <- .canon_uv(sw$U, sw$V)
      ed_cand <- build_eta_det(Uo = can$U, Vo = can$V)
      est_c <- eval_gh(build_eta_occ(), ed_cand)
      gain <- 2 * (est_c$total_loglik - ll_cur)
      kc <- ncol(can$U)
      S_eng <- sum(W0_obs_full * outer(can$U[, kc]^2, can$V[, kc]^2))
      thr <- .jsdm_rank_price(S_eng, n_obs_eff, S, ic = ic, alpha = alpha, n_eff = V_n * S)
      acc <- is.finite(gain) && (gain > thr)
      obs_rank_trace <- rbind(obs_rank_trace, data.frame(k = ko, loglik = est_c$total_loglik,
                                                         gain = gain, threshold = thr, accepted = acc))
      if (verbose) message(sprintf("  [Observer rank %d] gain=%.1f thr=%.1f -> %s",
                                   ko, gain, thr, if (acc) "ACCEPT" else "STOP"))
      if (!acc) break
      U_obs <- can$U; V_obs <- can$V; ll_cur <- est_c$total_loglik; tau_cur <- est_c$tau
      W_det <- tau_cur[visit_unit, , drop = FALSE]
    }
    if (ncol(V_obs) > 0L) {
      pen_u_obs <- rep(0.25, ncol(V_obs))
      pen_v_obs <- rep(0.25, ncol(V_obs))
      hit_obs_cap <- (ncol(V_obs) == max_ko && utils::tail(obs_rank_trace$accepted, 1L))
      if (use_lbfgs) {
        lb2 <- run_lbfgs(iters = min(40L, max(20L, max_lbfgs %/% 4L)), rtol = 1e-6)
        ll_trace <- c(ll_trace, lb2$trace[-1L])
      }
      est_cur <- eval_gh(build_eta_occ(), build_eta_det())
      ll_cur <- est_cur$total_loglik
      tau_cur <- est_cur$tau
    }
  }

  # ---- STAGE 3: Automatic Rank Selection for Spatial B-Spline / Site Factors ----
  sp_rank_trace <- data.frame(k = 0L, loglik = ll_cur, gain = 0, threshold = 0, accepted = TRUE)
  hit_spatial_cap <- FALSE
  if (max_spatial_rank > 0L && n_sites >= 6L) {
    eo_base <- build_eta_occ()
    psi0 <- stats::plogis(.clamp(eo_base, -15, 15))
    w_occ_u <- pmax(psi0 * (1 - psi0) - ifelse(any_seen > 0L, 0.0, tau_cur * (1 - tau_cur)), 1e-6)
    dim(w_occ_u) <- dim(eo_base)
    # Discount baseline information by waterbody random-effect variance sigma_w^2
    sw_cur <- get_sigma_w()
    W0_site <- matrix(0, n_sites, S)
    ws_rs <- rowsum(w_occ_u, u_site, reorder = FALSE)
    W0_site[as.integer(rownames(ws_rs)), ] <- ws_rs
    if (use_re) {
      for (j in seq_len(S)) W0_site[, j] <- W0_site[, j] / (1 + W0_site[, j] * sw_cur[j]^2)
    }
    n_site_eff <- sum(rowSums(W0_site) > 1e-4)

    if (!is.null(B_sp_u)) {
      M_sp <- ncol(B_sp_u)
      max_ks <- min(as.integer(max_spatial_rank), M_sp - 1L, S - 1L)
      lam_sp_prop <- 1.5
      for (ks in seq_len(max_ks)) {
        # Exact GH-marginalized site score: d ell_marg / d eta_s = r_post / sigma_w^2 (or tau - psi)
        if (use_re && any(get_sigma_w() > 1e-3)) {
          sw_now <- get_sigma_w()
          G_site_m <- sweep(est_cur$r_post, 2L, pmax(0.05, sw_now^2), "/")
          G_sp <- crossprod(B_sp_site, G_site_m)
        } else {
          eo_c <- build_eta_occ()
          psi_c <- stats::plogis(.clamp(eo_c, -15, 15))
          G_sp <- crossprod(B_sp_u, tau_cur - psi_c)
        }
        sv <- svd(G_sp, nu = 1L, nv = 1L)
        a_new <- sv$u[, 1L]
        a_rms <- sqrt(max(1e-8, mean((B_sp_site[vis_sites, , drop = FALSE] %*% a_new)^2)))
        a_new <- a_new / a_rms
        v_new <- sv$v[, 1L] * 0.4
        Asp_c <- cbind(A_sp, a_new); Vsp_c <- cbind(V_sp, v_new)
        lam_c <- c(lam_sp, lam_sp_prop)
        pen_v_c <- c(pen_v_sp, 0.25)

        if (use_lbfgs) {
          # Quick exact GH L-BFGS jointly updating (B_occ, A_sp, V_sp, log_sigma_w)
          # so smooth spatial factors cleanly peel out of sigma_w and de-confound X_occ!
          lb_c <- occ_lbfgs_cpp(
            any_seen = any_seen, Y = Y, start_v = st_v, end_v = en_v,
            unit_site = u_site, unit_year = u_year,
            visit_week = if (use_phen) v_week else integer(0),
            visit_obs = if (!is.null(v_obs)) v_obs else integer(0),
            N_sites = n_sites, N_years = n_years,
            N_weeks = max(1L, dat$n_weeks), N_obs = max(1L, n_obs),
            X_occ_site = Xo_site, B_time_yr = Bt_yr,
            X_det = Xd, B_phen_wk = Bp_wk,
            B_sp_site = B_sp_site,
            B_st_u = matrix(0, U_n, 0L),
            B_occ0 = B_occ, B_time0 = B_time, B_det0 = B_det, B_phen0 = B_phen,
            log_sigma_w0 = log_sigma_w,
            A_sp0 = Asp_c, V_sp0 = Vsp_c,
            A_st0 = matrix(0, 0L, 0L), V_st0 = matrix(0, S, 0L),
            U_obs0 = U_obs, V_obs0 = V_obs,
            pm_occ = pm_occ, pp_occ = pp_occ, pm_det = pm_det, pp_det = pp_det,
            S_time = if (use_time) tb_obj$S else S_zero, lam_time = lam_time,
            S_phen = if (use_phen) phen_obj$S else S_zero, lam_phen = lam_phen,
            phen_overall = if (use_phen) phen_overall else numeric(0),
            S_sp = sp_basis$S, lam_sp = lam_c, pen_v_sp = pen_v_c,
            S_st = S_zero, lam_st = 1.0, pen_v_st = 0.25,
            pen_u_obs = if (length(pen_u_obs)) pen_u_obs else 0.25,
            pen_v_obs = if (length(pen_v_obs)) pen_v_obs else 0.25,
            use_site_re = use_re, sw_prior_prec = 0.08,
            fix_env_slopes = FALSE, max_iter = 25L, m_hist = 12L,
            rel_tol = 1e-5, grad_tol = 1e-3, ncores = ncores, fix_det = TRUE
          )
          A_cand <- lb_c$A_sp; V_cand <- lb_c$V_sp
          U_cand <- B_sp_site %*% A_cand
          ll_cand <- lb_c$loglik
          gain <- 2 * (ll_cand - ll_cur)
        } else {
          eo_c <- build_eta_occ()
          eo_in <- eo_c + (B_sp_u %*% a_new) %*% t(v_new)
          sw_f <- basis_factor_sweep_cpp(tau_cur, W_occ_ones, eo_in, B_sp_u, Asp_c, Vsp_c,
                                         sp_basis$S, lam_c, 0.25, 1L, 1.0, cycles = 3L, ncores = ncores)
          A_cand <- sw_f$A; V_cand <- sw_f$V; U_cand <- B_sp_site %*% A_cand
          est_c <- eval_gh(build_eta_occ(Us = U_cand, Vs = V_cand), build_eta_det())
          ll_cand <- est_c$total_loglik
          gain <- 2 * (ll_cand - ll_cur)
          lb_c <- NULL
        }

        kc <- ncol(A_cand)
        # Penalised smooth GP effective degrees of freedom (Wood REML edf <= M_sp)
        sp_edf_c <- spatial_reml_update_cpp(W0_site, B_sp_site, sp_basis$S, A_cand, V_cand, lam_c)
        edf_k <- sp_edf_c$edf[kc]
        u_last_s <- U_cand[, kc]
        S_eng <- sum(W0_site * outer(u_last_s^2, V_cand[, kc]^2))
        m_eff_sp <- min(max(2.0, edf_k), max(1, n_site_eff - Po))
        thr <- .jsdm_rank_price(S_eng, m_eff_sp, S, ic = ic, alpha = alpha, n_eff = U_n * S)
        acc <- is.finite(gain) && (gain > thr)
        sp_rank_trace <- rbind(sp_rank_trace, data.frame(k = ks, loglik = ll_cand,
                                                         gain = gain, threshold = thr, accepted = acc))
        if (verbose) message(sprintf("  [Spatial B-spline rank %d] gain=%.1f thr=%.1f (edf=%.1f) -> %s",
                                     ks, gain, thr, edf_k, if (acc) "ACCEPT" else "STOP"))
        if (!acc) break
        A_sp <- A_cand; V_sp <- V_cand; U_sp <- U_cand
        lam_sp <- lam_c; pen_v_sp <- pen_v_c
        if (!is.null(lb_c)) {
          B_occ <- lb_c$B_occ; dimnames(B_occ) <- list(colnames(Xo_site), sp_names)
          if (use_time) B_time <- lb_c$B_time
          B_det <- lb_c$B_det; dimnames(B_det) <- list(colnames(Xd), sp_names)
          if (use_phen) { B_phen <- lb_c$B_phen; phen_overall <- rowMeans(B_phen) }
          if (use_re) log_sigma_w <- lb_c$log_sigma_w
          if (ncol(V_obs) > 0L) { U_obs <- lb_c$U_obs; V_obs <- lb_c$V_obs }
        }
        est_cur <- eval_gh(build_eta_occ(), build_eta_det())
        ll_cur <- est_cur$total_loglik
        tau_cur <- est_cur$tau
      }
      if (ncol(V_sp) > 0L) {
        hit_spatial_cap <- (ncol(V_sp) == max_ks && utils::tail(sp_rank_trace$accepted, 1L))
      }
    } else {
      max_ks <- min(as.integer(max_spatial_rank), n_sites - Po - 1L, S - 1L)
      for (ks in seq_len(max_ks)) {
        eo_c <- build_eta_occ()
        psi_c <- stats::plogis(.clamp(eo_c, -15, 15))
        G_site <- matrix(0, n_sites, S)
        rs <- rowsum(tau_cur - psi_c, u_site, reorder = FALSE)
        G_site[as.integer(rownames(rs)), ] <- rs
        G_pre <- G_site / sqrt(pmax(W0_site, 0.25))
        sv <- svd(G_pre, nu = 1L, nv = 1L)
        u_new <- sv$u[, 1L] * sqrt(max(1, n_site_eff)) * 0.25
        v_new <- sv$v[, 1L] * sqrt(S) * 0.25
        Us_c <- cbind(U_sp, u_new); Vs_c <- cbind(V_sp, v_new)
        eo_in <- eo_c + u_new[u_site] %o% v_new
        sw_f <- grouped_factor_sweep_cpp(tau_cur, W_occ_ones, eo_in, Us_c, Vs_c, u_site,
                                         1L, 1.0, 0.25, 0.25, cycles = 4L, ncores = ncores)
        can <- .canon_uv(sw_f$U, sw_f$V)
        eo_cand <- build_eta_occ(Us = can$U, Vs = can$V)
        est_c <- eval_gh(eo_cand, build_eta_det())
        gain <- 2 * (est_c$total_loglik - ll_cur)
        kc <- ncol(can$U)
        S_eng <- sum(W0_site * outer(can$U[, kc]^2, can$V[, kc]^2))
        thr <- .jsdm_rank_price(S_eng, max(1, n_site_eff - Po), S, ic = ic, alpha = alpha, n_eff = U_n * S)
        acc <- is.finite(gain) && (gain > thr)
        sp_rank_trace <- rbind(sp_rank_trace, data.frame(k = ks, loglik = est_c$total_loglik,
                                                         gain = gain, threshold = thr, accepted = acc))
        if (!acc) break
        U_sp <- can$U; V_sp <- can$V; ll_cur <- est_c$total_loglik; tau_cur <- est_c$tau
      }
      hit_spatial_cap <- (ncol(V_sp) == max_ks && max_ks > 0L && utils::tail(sp_rank_trace$accepted, 1L))
    }
  }

  # ---- STAGE 4: Optional Automatic Spatiotemporal 3-D B-Spline Latent Factors ----
  st_rank_trace <- data.frame(k = 0L, loglik = ll_cur, gain = 0, threshold = 0, accepted = TRUE)
  if (!is.null(st_basis) && max_st_rank > 0L) {
    M_st <- ncol(B_st_u)
    max_kst <- min(as.integer(max_st_rank), M_st - 1L, S - 1L)
    eo_base <- build_eta_occ()
    psi0 <- stats::plogis(.clamp(eo_base, -15, 15))
    w_occ_u <- pmax(psi0 * (1 - psi0) - ifelse(any_seen > 0L, 0.0, tau_cur * (1 - tau_cur)), 1e-6)
    dim(w_occ_u) <- dim(eo_base)
    lam_st_prop <- 1.5
    for (kst in seq_len(max_kst)) {
      eo_c <- build_eta_occ()
      psi_c <- stats::plogis(.clamp(eo_c, -15, 15))
      G_st <- crossprod(B_st_u, tau_cur - psi_c)
      sv <- svd(G_st, nu = 1L, nv = 1L)
      a_new <- sv$u[, 1L]
      a_rms <- sqrt(max(1e-8, mean((B_st_u %*% a_new)^2)))
      a_new <- a_new / a_rms
      v_new <- sv$v[, 1L] * 0.35
      Ast_c <- cbind(A_st, a_new); Vst_c <- cbind(V_st, v_new)
      lam_stc <- c(lam_st, lam_st_prop)
      pen_vstc <- c(pen_v_st, 0.25)

      if (use_lbfgs) {
        use_sp_now <- !is.null(sp_basis) && ncol(A_sp) == ncol(V_sp) && ncol(V_sp) > 0L
        lb_st <- occ_lbfgs_cpp(
          any_seen = any_seen, Y = Y, start_v = st_v, end_v = en_v,
          unit_site = u_site, unit_year = u_year,
          visit_week = if (use_phen) v_week else integer(0),
          visit_obs = if (!is.null(v_obs)) v_obs else integer(0),
          N_sites = n_sites, N_years = n_years,
          N_weeks = max(1L, dat$n_weeks), N_obs = max(1L, n_obs),
          X_occ_site = Xo_site, B_time_yr = Bt_yr,
          X_det = Xd, B_phen_wk = Bp_wk,
          B_sp_site = if (use_sp_now) B_sp_site else matrix(0, n_sites, 0L),
          B_st_u = B_st_u,
          B_occ0 = B_occ, B_time0 = B_time, B_det0 = B_det, B_phen0 = B_phen,
          log_sigma_w0 = log_sigma_w,
          A_sp0 = if (use_sp_now) A_sp else matrix(0, 0L, 0L),
          V_sp0 = if (use_sp_now) V_sp else matrix(0, S, 0L),
          A_st0 = Ast_c, V_st0 = Vst_c,
          U_obs0 = U_obs, V_obs0 = V_obs,
          pm_occ = pm_occ, pp_occ = pp_occ, pm_det = pm_det, pp_det = pp_det,
          S_time = if (use_time) tb_obj$S else S_zero, lam_time = lam_time,
          S_phen = if (use_phen) phen_obj$S else S_zero, lam_phen = lam_phen,
          phen_overall = if (use_phen) phen_overall else numeric(0),
          S_sp = if (use_sp_now) sp_basis$S else S_zero,
          lam_sp = if (length(lam_sp)) lam_sp else 1.0,
          pen_v_sp = if (length(pen_v_sp)) pen_v_sp else 0.25,
          S_st = st_basis$S, lam_st = lam_stc, pen_v_st = pen_vstc,
          pen_u_obs = if (length(pen_u_obs)) pen_u_obs else 0.25,
          pen_v_obs = if (length(pen_v_obs)) pen_v_obs else 0.25,
          use_site_re = use_re, sw_prior_prec = 0.08,
          fix_env_slopes = FALSE, max_iter = 25L, m_hist = 12L,
          rel_tol = 1e-5, grad_tol = 1e-3, ncores = ncores, fix_det = TRUE
        )
        A_stc <- lb_st$A_st; V_stc <- lb_st$V_st
        ll_cand <- lb_st$loglik
        gain <- 2 * (ll_cand - ll_cur)
      } else {
        eo_in <- eo_c + (B_st_u %*% a_new) %*% t(v_new)
        sw_st <- basis_factor_sweep_cpp(tau_cur, W_occ_ones, eo_in, B_st_u, Ast_c, Vst_c,
                                        st_basis$S, lam_stc, 0.25, 1L, 1.0, cycles = 3L, ncores = ncores)
        A_stc <- sw_st$A; V_stc <- sw_st$V
        est_c <- eval_gh(build_eta_occ(Ast = A_stc, Vst = V_stc), build_eta_det())
        ll_cand <- est_c$total_loglik
        gain <- 2 * (ll_cand - ll_cur)
        lb_st <- NULL
      }
      kc <- ncol(A_stc)
      st_edf_c <- spatial_reml_update_cpp(w_occ_u, B_st_u, st_basis$S, A_stc, V_stc, lam_stc)
      edf_st <- st_edf_c$edf[kc]
      u_st_last <- as.numeric(B_st_u %*% A_stc[, kc])
      S_eng <- sum(w_occ_u * outer(u_st_last^2, V_stc[, kc]^2))
      thr <- .jsdm_rank_price(S_eng, min(max(2.0, edf_st), U_n), S, ic = ic, alpha = alpha, n_eff = U_n * S)
      acc <- is.finite(gain) && (gain > thr)
      st_rank_trace <- rbind(st_rank_trace, data.frame(k = kst, loglik = ll_cand,
                                                       gain = gain, threshold = thr, accepted = acc))
      if (verbose) message(sprintf("  [Spatiotemporal rank %d] gain=%.1f thr=%.1f (edf=%.1f) -> %s",
                                   kst, gain, thr, edf_st, if (acc) "ACCEPT" else "STOP"))
      if (!acc) break
      A_st <- A_stc; V_st <- V_stc; lam_st <- lam_stc; pen_v_st <- pen_vstc
      if (!is.null(lb_st)) {
        B_occ <- lb_st$B_occ; dimnames(B_occ) <- list(colnames(Xo_site), sp_names)
        if (use_time) B_time <- lb_st$B_time
        if (use_re) log_sigma_w <- lb_st$log_sigma_w
        if (!is.null(sp_basis) && ncol(V_sp) > 0L) {
          A_sp <- lb_st$A_sp; V_sp <- lb_st$V_sp; U_sp <- B_sp_site %*% A_sp
        }
      }
      est_cur <- eval_gh(build_eta_occ(), build_eta_det())
      ll_cur <- est_cur$total_loglik; tau_cur <- est_cur$tau
    }
  }

  # Helper: Joint GH + Louis + Spatial-Schur Information Computation
  compute_joint_info <- function(eo, ed) {
    vsp_sp <- if (!is.null(sp_basis) && ncol(V_sp) > 0L && ncol(A_sp) == ncol(V_sp)) {
      as.numeric(rowSums(sweep(V_sp^2, 2L, pmax(0.01, lam_sp), "/")))
    } else rep(0, S)
    occ_joint_info_cpp(
      any_seen = any_seen, Y = Y, start_v = st_v, end_v = en_v,
      unit_site = u_site, unit_year = u_year,
      visit_week = if (use_phen) v_week else integer(0),
      N_sites = n_sites,
      X_occ_site = Xo_site, B_time_yr = Bt_yr,
      X_det = Xd, B_phen_wk = Bp_wk,
      eta_occ = eo, eta_det = ed, sigma_w = get_sigma_w(),
      prec_occ = if (partial_pooling) pp_occ else matrix(1e-4, Po, S),
      prec_det = if (partial_pooling) pp_det else matrix(1e-4, Pd, S),
      S_time = if (use_time) tb_obj$S else S_zero, lam_time = lam_time,
      S_phen = if (use_phen) phen_obj$S else S_zero, lam_phen = lam_phen,
      B_sp_site = if (!is.null(sp_basis) && ncol(V_sp) > 0L) B_sp_site else matrix(0, n_sites, 0L),
      S_sp = if (!is.null(sp_basis) && ncol(V_sp) > 0L) sp_basis$S else S_zero,
      var_sp_species = vsp_sp, ncores = ncores
    )
  }

  # ---- STAGE 5: Outer REML Hyperparameter Updates + Full C++17 L-BFGS Convergence ----
  lbfgs_iters_total <- 0L
  grad_inf_final <- NA_real_
  converged_flag <- FALSE
  spatial_edf <- numeric(0)

  for (outer in seq_len(n_outer_reml)) {
    if (use_lbfgs) {
      it_cap <- if (outer < n_outer_reml) max(60L, max_lbfgs %/% 2L) else max_lbfgs
      rtol_o <- if (outer < n_outer_reml) max(1e-5, tol * 5) else tol
      lb <- run_lbfgs(iters = it_cap, rtol = rtol_o, gtol = 1e-3)
      lbfgs_iters_total <- lbfgs_iters_total + lb$iters
      grad_inf_final <- lb$grad_inf
      converged_flag <- isTRUE(lb$converged)
      ll_trace <- c(ll_trace, lb$trace[-1L])
      if (verbose) message(sprintf("  [Outer %d/%d L-BFGS: %d iters] marg_loglik = %.2f | grad_inf = %.2e | mean sigma_w = %.3f",
                                   outer, n_outer_reml, lb$iters, lb$loglik, lb$grad_inf, mean(get_sigma_w())))
    } else {
      for (em_i in seq_len(max(4L, max_em))) {
        re <- em_step(glm_steps = 1L)
        ll_trace <- c(ll_trace, re$total_loglik)
      }
      converged_flag <- TRUE
    }

    # Normalise spatial & observer factor scales cleanly (preserving U V^T & smoothness penalty!)
    if (!is.null(sp_basis) && ncol(V_sp) > 0L && ncol(A_sp) == ncol(V_sp)) {
      U_str_cur <- B_sp_site %*% A_sp
      rms <- sqrt(pmax(1e-12, colMeans(U_str_cur[vis_sites, , drop = FALSE]^2)))
      A_sp <- sweep(A_sp, 2L, rms, "/")
      V_sp <- sweep(V_sp, 2L, rms, "*")
      # Keep quadratic penalty lam_sp[d] * a_d^T S a_d invariant under a_d -> a_d / rms
      lam_sp <- pmax(0.01, pmin(500, lam_sp * (rms^2)))
      U_sp <- B_sp_site %*% A_sp
    }
    if (ncol(V_obs) > 0L) {
      can_o <- .canon_uv(U_obs, V_obs)
      U_obs <- can_o$U; V_obs <- can_o$V
      if (ncol(V_obs) < length(pen_v_obs)) {
        pen_u_obs <- pen_u_obs[seq_len(ncol(V_obs))]
        pen_v_obs <- pen_v_obs[seq_len(ncol(V_obs))]
      }
    }

    eo_now <- build_eta_occ(); ed_now <- build_eta_det()
    info_now <- compute_joint_info(eo_now, ed_now)

    # Exact REML hyperparameter updates using unbiased data-only marginalized variances!
    if (partial_pooling && S >= 4L) {
      dimnames(B_occ) <- list(colnames(Xo_site), sp_names)
      dimnames(B_det) <- list(colnames(Xd), sp_names)
      eb_occ <- .update_trait_phylo_eb(B_occ, info_now$var_data_occ,
                                       Tr = if (!is.null(dat$traits)) t(dat$traits) else NULL,
                                       C = dat$phylo, estimate_phylo = !is.null(dat$phylo),
                                       prior_mean_used = pm_occ, prior_prec_used = pp_occ)
      pm_occ <- eb_occ$prior_mean; pp_occ <- eb_occ$prior_prec
      eb_det <- .update_trait_phylo_eb(B_det, info_now$var_data_det,
                                       Tr = if (!is.null(dat$traits)) t(dat$traits) else NULL,
                                       C = dat$phylo, estimate_phylo = !is.null(dat$phylo),
                                       prior_mean_used = pm_det, prior_prec_used = pp_det)
      pm_det <- eb_det$prior_mean; pp_det <- eb_det$prior_prec
    }
    if (outer < n_outer_reml) {
      # REML Fellner-Schall spatial smoothness update (estimates spatial length-scale!)
      if (!is.null(sp_basis) && ncol(V_sp) > 0L && ncol(A_sp) == ncol(V_sp)) {
        sp_reml <- spatial_reml_update_cpp(info_now$h_site_marg, B_sp_site, sp_basis$S, A_sp, V_sp, lam_sp)
        lam_sp <- as.numeric(sp_reml$lam_sp)
        spatial_edf <- as.numeric(sp_reml$edf)
        for (d in seq_len(ncol(V_sp))) {
          pen_v_sp[d] <- max(0.05, min(20, S / max(1e-3, sum(V_sp[, d]^2))))
        }
      }
      if (ncol(V_obs) > 0L) {
        for (d in seq_len(ncol(V_obs))) {
          pen_u_obs[d] <- max(0.05, min(20, n_obs / max(1e-3, sum(U_obs[, d]^2))))
          pen_v_obs[d] <- max(0.05, min(20, S / max(1e-3, sum(V_obs[, d]^2))))
        }
      }
      if (!is.null(st_basis) && ncol(V_st) > 0L && ncol(A_st) == ncol(V_st)) {
        for (d in seq_len(ncol(V_st))) {
          pen_v_st[d] <- max(0.05, min(20, S / max(1e-3, sum(V_st[, d]^2))))
        }
      }
      if (use_time) {
        for (j in seq_len(S)) {
          bj <- B_time[, j]
          qf <- as.numeric(crossprod(bj, tb_obj$S %*% bj)) + sum(diag(tb_obj$S) * info_now$var_time_diag[, j])
          lam_time[j] <- max(0.05, min(200, max(1, Kt - 1) / max(1e-4, qf)))
        }
      }
      if (use_phen) {
        for (j in seq_len(S)) {
          dj <- B_phen[, j] - phen_overall
          qf <- as.numeric(crossprod(dj, phen_obj$S %*% dj)) + sum(diag(phen_obj$S) * info_now$var_phen_diag[, j])
          lam_phen[j] <- max(0.1, min(150, max(1, Kp - 1) / max(1e-4, qf)))
        }
      }
    }
  }

  # Final evaluation and calibrated joint GH + Louis + Spatial-Schur + Sandwich covariances
  eo_final <- build_eta_occ()
  ed_final <- build_eta_det()
  sw_final <- get_sigma_w()
  names(sw_final) <- sp_names
  est_final <- eval_gh(eo_final, ed_final, sw_final)
  ll_final <- est_final$total_loglik
  ci_res <- compute_joint_info(eo_final, ed_final)

  if (!is.null(sp_basis) && ncol(V_sp) > 0L && ncol(A_sp) == ncol(V_sp)) {
    sp_reml <- spatial_reml_update_cpp(ci_res$h_site_marg, B_sp_site, sp_basis$S, A_sp, V_sp, lam_sp)
    spatial_edf <- as.numeric(sp_reml$edf)
  }

  # Spatial signal fraction: smooth spatial field variance / (smooth + persistent waterbody RE variance)
  k_sp <- ncol(V_sp); k_obs <- ncol(V_obs); k_st <- ncol(V_st)
  U_str <- if (!is.null(sp_basis) && k_sp > 0L && ncol(A_sp) == k_sp) B_sp_site %*% A_sp else NULL
  A_sp_out <- if (!is.null(U_str)) A_sp else NULL
  spatial_signal <- numeric(0)
  if (!is.null(U_str)) {
    eta_sp_mat <- U_str[vis_sites, , drop = FALSE] %*% t(V_sp)
    var_smooth_sp <- apply(eta_sp_mat, 2L, stats::var)
    var_unstr_sp <- sw_final^2
    spatial_signal <- var_smooth_sp / pmax(1e-12, var_smooth_sp + var_unstr_sp)
    names(spatial_signal) <- sp_names
  }

  # Name all outputs cleanly and include Kass-Steffey hyperparameter uncertainty
  ks_occ <- if (partial_pooling && !is.null(eb_occ)) eb_occ$ks_var else matrix(0, Po, S)
  ks_det <- if (partial_pooling && !is.null(eb_det)) eb_det$ks_var else matrix(0, Pd, S)
  se_obs_occ_out  <- sqrt(ci_res$se_obs_occ^2 + ks_occ)
  se_sand_occ_out <- sqrt(ci_res$se_sand_occ^2 + ks_occ)
  se_obs_det_out  <- sqrt(ci_res$se_obs_det^2 + ks_det)
  se_sand_det_out <- sqrt(ci_res$se_sand_det^2 + ks_det)
  dimnames(B_occ) <- dimnames(se_obs_occ_out) <- dimnames(se_sand_occ_out) <- list(colnames(Xo_site), sp_names)
  dimnames(B_det) <- dimnames(se_obs_det_out) <- dimnames(se_sand_det_out) <- list(colnames(Xd), sp_names)
  if (k_sp > 0L) { colnames(U_sp) <- colnames(V_sp) <- paste0("SpLV", seq_len(k_sp)); rownames(V_sp) <- sp_names }
  if (k_obs > 0L) { colnames(U_obs) <- colnames(V_obs) <- paste0("ObsLV", seq_len(k_obs)); rownames(V_obs) <- sp_names }
  if (k_st > 0L) { colnames(A_st) <- colnames(V_st) <- paste0("StLV", seq_len(k_st)); rownames(V_st) <- sp_names }

  trends_mat <- if (use_time) {
    m <- Bt_yr %*% B_time
    colnames(m) <- sp_names; rownames(m) <- paste0("Year", seq_len(n_years))
    m
  } else NULL
  phen_mat <- if (use_phen) {
    m <- Bp_wk %*% B_phen
    colnames(m) <- sp_names; rownames(m) <- paste0("Week", seq_len(nrow(m)))
    m
  } else NULL

  mk_cor <- function(Vmat) {
    if (ncol(Vmat) == 0L) {
      m <- diag(1.0, S); dimnames(m) <- list(sp_names, sp_names); return(m)
    }
    cv <- tcrossprod(Vmat)
    ds <- sqrt(pmax(1e-12, diag(cv)))
    m <- cv / outer(ds, ds); diag(m) <- 1.0
    dimnames(m) <- list(sp_names, sp_names); m
  }

  structure(list(
    mode = "occupancy",
    family = .parse_jsdm_family("binomial"),
    ic = ic, alpha = alpha,
    n_sites = n_sites, n_years = n_years, n_units = U_n,
    n_visits = V_n, n_species = S, n_observers = n_obs,
    species = sp_names,
    train_sites = vis_sites,
    beta = B_occ,
    se_obs = se_obs_occ_out,
    se_sand = se_sand_occ_out,
    cov_obs = array(ci_res$cov_occ, dim = c(Po, Po, S)),
    cov_sand = array(ci_res$cov_sand_occ, dim = c(Po, Po, S)),
    cov_time_obs = if (use_time) array(ci_res$cov_time_obs, dim = c(Kt, Kt, S)) else NULL,
    cov_time_sand = if (use_time) array(ci_res$cov_time_sand, dim = c(Kt, Kt, S)) else NULL,
    cov_it_obs = if (use_time) array(ci_res$cov_it_obs, dim = c(1L + Kt, 1L + Kt, S)) else NULL,
    cov_it_sand = if (use_time) array(ci_res$cov_it_sand, dim = c(1L + Kt, 1L + Kt, S)) else NULL,
    beta_det = B_det,
    se_obs_det = se_obs_det_out,
    se_sand_det = se_sand_det_out,
    G = if (!is.null(eb_occ)) eb_occ$G else NULL,
    G_se = if (!is.null(eb_occ)) eb_occ$G_se else NULL,
    G_det = if (!is.null(eb_det)) eb_det$G else NULL,
    G_det_se = if (!is.null(eb_det)) eb_det$G_se else NULL,
    phylo_signal = if (!is.null(eb_occ) && !is.null(dat$phylo)) eb_occ$rho else NA_real_,
    phylo_signal_det = if (!is.null(eb_det) && !is.null(dat$phylo)) eb_det$rho else NA_real_,
    site_re = use_re,
    sigma_w = sw_final,
    r_post = est_final$r_post,
    k = k_sp, k_spatial = k_sp, k_obs = k_obs, k_st = k_st,
    hit_spatial_cap = hit_spatial_cap,
    hit_obs_cap = hit_obs_cap,
    U = U_sp, V = V_sp,
    U_spatial_str = U_str,
    A_spatial = A_sp_out, lam_spatial = lam_sp, spatial_edf = spatial_edf,
    spatial_basis = sp_basis, spatial_signal = spatial_signal,
    U_obs = U_obs, V_obs = V_obs,
    A_st = A_st, V_st = V_st, st_basis = st_basis,
    temporal_basis = tb_obj, B_time = B_time, lam_time = lam_time, temporal_trends = trends_mat,
    phenology_basis = phen_obj, B_phen = B_phen, lam_phen = lam_phen, phenology = phen_mat,
    phenology_overall = if (use_phen) as.numeric(Bp_wk %*% phen_overall) else NULL,
    priors = list(pm_occ = pm_occ, pp_occ = pp_occ, pm_det = pm_det, pp_det = pp_det,
                  pen_v_sp = pen_v_sp, pen_u_obs = pen_u_obs, pen_v_obs = pen_v_obs,
                  lam_st = lam_st, pen_v_st = pen_v_st),
    R_sp = mk_cor(V_sp),
    R_obs = mk_cor(V_obs),
    R_st = mk_cor(V_st),
    eta_occ = eo_final, psi = stats::plogis(eo_final),
    eta_det = ed_final, p_det = stats::plogis(ed_final),
    tau = est_final$tau,
    loglik = ll_final,
    loglik_species = est_final$loglik_species,
    converged = converged_flag,
    grad_inf = grad_inf_final,
    lbfgs_iters = lbfgs_iters_total,
    em_trace = ll_trace,
    rank_trace = sp_rank_trace,
    obs_rank_trace = obs_rank_trace,
    st_rank_trace = st_rank_trace,
    X_occ = Xo_site, X_det_names = colnames(Xd),
    unit_site = u_site, unit_year = u_year,
    traits = dat$traits, phylo = dat$phylo, coords = dat$coords,
    ncores = ncores, elapsed = proc.time()[3] - t0
  ), class = "autoJSDM")
}
