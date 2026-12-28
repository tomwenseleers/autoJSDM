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
  # BIC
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
  # Prepend Intercept if not already present (constant 1 column)
  has_int <- any(apply(M, 2L, function(col) all(abs(col - 1) < 1e-10)))
  if (!has_int) M <- cbind(Intercept = 1.0, M)
  M
}

# Canonicalise latent factor pair (U, V) so U has unit-variance columns sorted by descending norm
.canon_uv <- function(U, V) {
  K <- ncol(U)
  if (K == 0L) return(list(U = U, V = V, d = numeric(0)))
  # Orthogonalise via SVD of U V^T without forming dense N x S if large: QR on U and V!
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
  # Scale U to unit RMS (sd ~ 1) and put amplitude in V
  rms <- sqrt(pmax(1e-12, colMeans(Un^2)))
  Un <- sweep(Un, 2L, rms, "/")
  Vn <- sweep(Vn, 2L, dn * rms, "*")
  # Deterministic sign convention
  for (j in seq_along(keep)) {
    sgn <- sign(Vn[which.max(abs(Vn[, j])), j])
    if (sgn < 0) { Un[, j] <- -Un[, j]; Vn[, j] <- -Vn[, j] }
  }
  list(U = Un, V = Vn, d = dn)
}

#' Prepare Opportunistic Checklist Data for Site-Occupancy JSDM
#'
#' Organises visit-level species detection checklists into contiguous
#' `(site, year)` visit blocks required by \code{\link{occ_jsdm}} and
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
  # Direct ingestion of Fajgenblat et al. (2025) Stan datalist format
  if (is.list(Y) && !is.data.frame(Y) && !is.null(Y$Y) && !is.null(Y$any_seen)) {
    dl <- Y
    Y_mat <- as.matrix(dl$Y); storage.mode(Y_mat) <- "double"
    if (is.null(colnames(Y_mat))) colnames(Y_mat) <- sprintf("Sp%02d", seq_len(ncol(Y_mat)))
    seen <- as.matrix(dl$any_seen); storage.mode(seen) <- "integer"
    # Note: in F1_Demo site/year have length N_sites*N_years while in F3_Application length N_visited_units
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
  # Preserve integer indices so subsets stay aligned with X_occ, coords, and observer IDs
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

  # Sort visits contiguously by (site, year) so each unit occupies [start_v, end_v]
  ord <- order(site_i, year_i)
  Y_mat <- Y_mat[ord, , drop = FALSE]
  site_i <- site_i[ord]; year_i <- year_i[ord]
  if (!is.null(week_i)) week_i <- week_i[ord]
  if (!is.null(obs_i)) obs_i <- obs_i[ord]
  Xd <- if (is.null(X_det)) .prep_design(NULL, V) else .prep_design(as.matrix(X_det)[ord, , drop = FALSE], V, "det")
  Xo <- .prep_design(X_occ, n_s, "env")

  # Identify contiguous (site, year) unit spans
  unit_key <- (site_i - 1L) * n_y + year_i
  chg <- c(TRUE, unit_key[-1L] != unit_key[-V])
  st_v <- which(chg)
  en_v <- c(st_v[-1L] - 1L, V)
  U <- length(st_v)
  unit_site <- site_i[st_v]
  unit_year <- year_i[st_v]

  # Confirmed presence matrix any_seen (U x S)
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
#' Fit either a **standard (perfect-detection) JSDM** (presence-absence
#' Bernoulli-logit, count Poisson or Negative Binomial NB2, Gaussian, or Gamma
#' with native missing-value support) or a **spatiotemporal site-occupancy JSDM**
#' for opportunistically collected citizen-science checklists (disentangling
#' imperfect detection, cyclic seasonal phenology, observer-species reporting
#' latent factors, environmental covariates, trait-phylogeny partial pooling,
#' interannual trends, and spatial/spatiotemporal co-occurrence latent factors).
#'
#' All latent factor dimensions are selected automatically via a
#' Fisher-information penalised likelihood criterion (\code{ic = "prediction"},
#' \code{"support"}, or \code{"bic"}), paired with calibrated observed-information
#' (Louis missing-information) and site-clustered Huber--White sandwich 95\%
#' confidence intervals and exact finite-sample Universal Inference
#' (\code{\link{validate_jsdm}}).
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
#'   correlation matrix for phylogenetic partial pooling and Pagel's \eqn{\rho}
#'   estimation.
#' @param coords Optional \code{N_sites x 2} spatial coordinates for B-spline
#'   projected spatial (and spatiotemporal) GP latent factors.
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
#' @param max_rank Maximum spatial/site latent co-occurrence factors (default \code{6L}).
#' @param max_obs_rank Maximum observer-species detection factors (default \code{4L}).
#' @param max_st_rank Maximum spatiotemporal latent factors (default \code{0L};
#'   set \code{> 0} to enable 3-D spatiotemporal B-spline factors).
#' @param n_spatial_knots 1-D B-spline knot count per spatial axis (default \code{8L}).
#' @param n_phenology_knots Cyclic spline knots for phenology (default \code{10L}).
#' @param partial_pooling Logical; apply REML Empirical-Bayes trait + phylogeny
#'   partial pooling across species slopes (default \code{TRUE}).
#' @param spatial_smooth Logical; decompose site latent factors into smooth
#'   spatial B-spline GP + unstructured site components when \code{coords} is
#'   supplied (default \code{TRUE}).
#' @param temporal_trends Logical; fit smooth species-specific interannual trends
#'   when \code{n_years >= 2} (default \code{TRUE}).
#' @param max_em Maximum occupancy-detection EM iterations (default \code{35L}).
#' @param tol Relative log-likelihood convergence tolerance (default \code{1e-4}).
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
                 max_rank = 6L, max_obs_rank = 4L, max_st_rank = 0L,
                 n_spatial_knots = 8L, n_phenology_knots = 10L,
                 partial_pooling = TRUE, spatial_smooth = TRUE,
                 temporal_trends = TRUE,
                 max_em = 35L, tol = 1e-4, ncores = NULL, verbose = FALSE, ...) {
  ic <- match.arg(ic)
  if (is.null(ncores)) ncores <- max(1L, parallel::detectCores(logical = TRUE) %/% 2L)
  ncores <- max(1L, as.integer(ncores))

  # Auto-dispatch to site-occupancy spatiotemporal mode when checklist structure is given
  is_occ <- inherits(Y, "autoJSDM_data") || !is.null(site) ||
    (is.list(Y) && !is.data.frame(Y) && !is.null(Y$any_seen))

  if (is_occ) {
    dat <- if (inherits(Y, "autoJSDM_data")) Y else {
      prep_opportunistic_data(Y = Y, site = site, year = year, week = week,
                              observer = observer, X_occ = X, X_det = X_det,
                              traits = traits, phylo = phylo, coords = coords, ...)
    }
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
      max_em = as.integer(max_em), tol = tol,
      ncores = ncores, verbose = isTRUE(verbose)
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
                     alpha = 0.05, max_rank = 6L, max_obs_rank = 4L,
                     max_st_rank = 0L, n_spatial_knots = 8L,
                     n_phenology_knots = 10L, partial_pooling = TRUE,
                     spatial_smooth = TRUE, temporal_trends = TRUE,
                     max_em = 35L, tol = 1e-4, ncores = NULL, verbose = FALSE, ...) {
  jsdm(Y = Y, X = X_occ, family = "binomial", traits = traits, phylo = phylo,
       coords = coords, site = site, year = year, week = week,
       observer = observer, X_det = X_det, ic = ic, alpha = alpha,
       max_rank = max_rank, max_obs_rank = max_obs_rank,
       max_st_rank = max_st_rank, n_spatial_knots = n_spatial_knots,
       n_phenology_knots = n_phenology_knots, partial_pooling = partial_pooling,
       spatial_smooth = spatial_smooth, temporal_trends = temporal_trends,
       max_em = max_em, tol = tol, ncores = ncores, verbose = verbose, ...)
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

  # Spatial basis if coords supplied
  sp_basis <- if (!is.null(coords) && spatial_smooth && N >= 12L) {
    make_spatial_basis(coords, n_knots_1d = min(n_spatial_knots, max(4L, floor(sqrt(N / 2)))))
  } else NULL

  # Helper: exact log-likelihood on observed entries
  eval_ll <- function(eta, th = fam$theta) {
    idx <- which(obs_mask)
    yv <- Y_clean[idx]; ev <- pmax(-20, pmin(20, eta[idx]))
    if (fam$id == 1L) return(sum(yv * ev - log1p(exp(pmin(ev, 35)))))
    if (fam$id == 0L) {
      # Gaussian profile dispersion estimated later
      return(-0.5 * sum((yv - ev)^2))
    }
    if (fam$id == 2L) return(sum(yv * ev - exp(ev) - lgamma(yv + 1)))
    if (fam$id == 3L) {
      mu <- exp(ev)
      return(sum(lgamma(yv + th) - lgamma(th) - lgamma(yv + 1) + th * log(th) +
                   yv * ev - (yv + th) * log(th + mu)))
    }
    sum(-yv * exp(-ev) - ev)
  }

  # Initialise B (P x S) and baseline GLM fit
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

  # Step 1: Fit covariate baseline with REML trait-phylogeny partial pooling
  eb_res <- NULL
  n_eb_outer <- if (partial_pooling && S >= 4L) 4L else 1L
  for (it in seq_len(n_eb_outer)) {
    fit_b <- penalised_glm_cols_cpp(Y_clean, W_mat, off_zero, Xo, B,
                                    prior_mean, prior_prec, S_zero, 0.0,
                                    fam$id, fam$theta, 5L, ncores)
    B <- fit_b$B
    if (partial_pooling && S >= 4L) {
      eb_res <- .update_trait_phylo_eb(B, fit_b$diag_var,
                                       Tr = if (!is.null(Tr)) t(Tr) else NULL,
                                       C = C_ph, estimate_phylo = !is.null(C_ph))
      prior_mean <- eb_res$prior_mean
      prior_prec <- eb_res$prior_prec
    }
  }
  dimnames(B) <- list(colnames(Xo), sp_names)
  eta_base <- Xo %*% B

  # For NB2 with auto_theta, profile size parameter once on baseline
  if (isTRUE(fam$auto_theta) && fam$id == 3L) {
    opt_th <- stats::optimize(function(lt) eval_ll(eta_base, exp(lt)),
                              interval = c(log(0.2), log(50)), maximum = TRUE)
    fam$theta <- exp(opt_th$maximum)
  }
  # Estimate Gaussian dispersion phi from baseline residual variance
  phi <- if (fam$id == 0L) {
    max(1e-6, sum((Y_clean[obs_mask] - eta_base[obs_mask])^2) / max(1, sum(obs_mask) - P * S))
  } else 1.0

  # Frozen baseline Fisher weights W0 (N x S) for rank calibration
  W0 <- matrix(0, N, S)
  if (fam$id == 1L) {
    p0 <- stats::plogis(pmax(-15, pmin(15, eta_base)))
    W0[] <- pmax(1e-6, p0 * (1 - p0)) * W_mat
  } else if (fam$id == 0L) {
    W0[] <- (1 / phi) * W_mat
  } else if (fam$id == 2L) {
    W0[] <- pmax(1e-6, exp(pmax(-15, pmin(15, eta_base)))) * W_mat
  } else if (fam$id == 3L) {
    mu0 <- exp(pmax(-15, pmin(15, eta_base)))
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
    # Compute Pearson-like score residual matrix for SVD seeding
    mu_c <- fam$linkinv(.clamp(eta_cur, -15, 15))
    G_res <- if (fam$id == 3L) {
      fam$theta * (Y_clean - mu_c) / (fam$theta + mu_c)
    } else if (fam$id == 4L) {
      Y_clean / pmax(1e-8, mu_c) - 1
    } else {
      Y_clean - mu_c
    }
    G_res[!obs_mask] <- 0
    # Precondition by 1/sqrt(W0) softly
    G_pre <- G_res / sqrt(pmax(W0, 0.05))
    sv <- svd(G_pre, nu = 1L, nv = 1L)
    u_new <- sv$u[, 1L] * sqrt(N) * 0.25
    v_new <- sv$v[, 1L] * sqrt(S) * 0.25

    U_cand <- cbind(U, u_new); V_cand <- cbind(V, v_new)
    eta_in <- eta_cur + tcrossprod(u_new, v_new)
    sw <- grouped_factor_sweep_cpp(Y_clean, W_mat, eta_in, U_cand, V_cand,
                                   grp_all, fam$id, fam$theta, pen_lv, pen_lv,
                                   cycles = 6L, ncores = ncores)
    # Jointly refit B once for accurate deviance gain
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

    # Scaled deviance drop = 2 * (ll_cand - ll_cur) / phi
    gain <- 2 * (ll_cand - ll_cur) / phi
    # Compute Fisher energy S_d of the newly added (weakest) factor
    k_c <- ncol(can$U)
    u_last <- can$U[, k_c]; v_last <- can$V[, k_c]
    S_eng <- sum(W0 * outer(u_last^2, v_last^2))
    # Effective degrees of freedom adjusted for covariate projection & spatial smoothness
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
  U_str <- NULL; U_unstr <- NULL; spatial_signal <- numeric(0); A_sp <- NULL
  if (k_hat > 0L) {
    for (pol in seq_len(2L)) {
      lv <- tcrossprod(U, V)
      fb <- penalised_glm_cols_cpp(Y_clean, W_mat, lv, Xo, B,
                                   prior_mean, prior_prec, S_zero, 0.0,
                                   fam$id, fam$theta, 4L, ncores)
      B <- fb$B
      if (partial_pooling && S >= 4L) {
        eb_res <- .update_trait_phylo_eb(B, fb$diag_var,
                                         Tr = if (!is.null(Tr)) t(Tr) else NULL,
                                         C = C_ph, estimate_phylo = !is.null(C_ph))
        prior_mean <- eb_res$prior_mean
        prior_prec <- eb_res$prior_prec
      }
      sw <- grouped_factor_sweep_cpp(Y_clean, W_mat, Xo %*% B + lv, U, V,
                                     grp_all, fam$id, fam$theta, pen_lv, pen_lv,
                                     cycles = 5L, ncores = ncores)
      can <- .canon_uv(sw$U, sw$V)
      U <- can$U; V <- can$V
    }
    eta_cur <- Xo %*% B + tcrossprod(U, V)
    ll_cur <- eval_ll(eta_cur)

    # Smooth spatial projection of U onto B-spline GP basis if coords given
    if (!is.null(sp_basis)) {
      Bs <- sp_basis$B; Ss <- sp_basis$S
      BtB <- crossprod(Bs)
      # Tune smoothness lambda via GCV per latent axis
      A_sp <- matrix(0, ncol(Bs), k_hat)
      U_str <- matrix(0, N, k_hat)
      U_unstr <- matrix(0, N, k_hat)
      spatial_signal <- numeric(k_hat)
      lams <- 10^seq(-2, 3, length.out = 16L)
      for (d in seq_len(k_hat)) {
        ud <- U[, d]
        best_gcv <- Inf; best_a <- rep(0, ncol(Bs))
        for (lm in lams) {
          ad <- solve(BtB + lm * Ss, crossprod(Bs, ud))
          fit_u <- as.numeric(Bs %*% ad)
          edf <- sum(diag(solve(BtB + lm * Ss, BtB)))
          gcv <- mean((ud - fit_u)^2) / max(1e-4, (1 - edf / N)^2)
          if (gcv < best_gcv) { best_gcv <- gcv; best_a <- ad }
        }
        A_sp[, d] <- best_a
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

  # Step 4: Exact observed-information & site-clustered Huber-White sandwich SEs
  prec_for_ci <- if (partial_pooling) prior_prec else matrix(1e-6, P, S)
  ci_res <- glm_sandwich_cov_cpp(Y_clean, W_mat, Xo, eta_cur, seq_len(N), N,
                                 prec_for_ci, fam$id, fam$theta, ncores)
  se_obs <- ci_res$se_obs * sqrt(phi)
  se_sand <- ci_res$se_sand * sqrt(phi)
  dimnames(se_obs) <- dimnames(se_sand) <- dimnames(B)

  # Residual interspecific co-occurrence correlation matrix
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
    k = k_hat, U = U, V = V,
    U_spatial_str = U_str, U_spatial_unstr = U_unstr,
    A_spatial = A_sp, spatial_basis = sp_basis,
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
# Mode 2: Opportunistic Spatiotemporal Site-Occupancy JSDM (Fajgenblat et al. 2025)
# ===========================================================================
.fit_jsdm_occupancy <- function(dat, ic, alpha, max_spatial_rank, max_obs_rank,
                                max_st_rank, n_spatial_knots, n_phenology_knots,
                                partial_pooling, spatial_smooth, temporal_trends,
                                max_em, tol, ncores, verbose) {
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

  # Unit-expanded environmental covariates X_occ_u (U_n x Po)
  Xo_site <- dat$X_occ
  Po <- ncol(Xo_site)
  Xo_u <- Xo_site[u_site, , drop = FALSE]
  Xd <- dat$X_det
  Pd <- ncol(Xd)

  # Visit-to-unit map for expanding tau (U_n x S) -> W_det (V_n x S)
  visit_unit <- rep.int(seq_len(U_n), dat$n_visits_unit)
  W_occ_ones <- matrix(1.0, 1L, 1L)

  # Build smooth temporal basis (if n_years >= 2 and temporal_trends)
  use_time <- isTRUE(temporal_trends) && n_years >= 2L
  if (use_time) {
    tb_obj <- make_temporal_basis(seq_len(n_years))
    Bt_u <- tb_obj$B[u_year, , drop = FALSE]
    Kt <- ncol(tb_obj$B)
    B_time <- matrix(0, Kt, S)
    lam_time <- rep(1.0, S)
  } else {
    tb_obj <- NULL; Bt_u <- NULL; Kt <- 0L; B_time <- NULL; lam_time <- NULL
  }

  # Build cyclic phenology basis (if week supplied)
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
    Bp_v <- phen_obj$B[v_week, , drop = FALSE]
    Kp <- ncol(phen_obj$B)
    B_phen <- matrix(0, Kp, S)
    phen_overall <- rep(0, Kp)
    lam_phen <- rep(1.5, S)
  } else {
    phen_obj <- NULL; Bp_v <- NULL; Kp <- 0L; B_phen <- NULL; phen_overall <- NULL; lam_phen <- NULL
  }

  # Build spatial B-spline basis if coords provided
  sp_basis <- if (!is.null(dat$coords) && spatial_smooth && n_sites >= 12L) {
    make_spatial_basis(dat$coords, n_knots_1d = min(n_spatial_knots, max(4L, floor(sqrt(n_sites / 2)))))
  } else NULL
  B_sp_u <- if (!is.null(sp_basis)) sp_basis$B[u_site, , drop = FALSE] else NULL

  # Build spatiotemporal basis if requested
  st_basis <- if (!is.null(dat$coords) && max_st_rank > 0L && n_years >= 3L && n_sites >= 12L) {
    make_spatiotemporal_basis(dat$coords, seq_len(n_years),
                              n_knots_1d = min(5L, max(4L, n_spatial_knots %/% 2L)),
                              n_knots_time = min(4L, max(3L, n_years %/% 3L)))
  } else NULL
  B_st_u <- if (!is.null(st_basis)) .eval_st_units(st_basis, u_site, u_year) else NULL

  # Initialise occupancy & detection intercepts smartly from empirical detection rates
  B_occ <- matrix(0, Po, S, dimnames = list(colnames(Xo_site), sp_names))
  B_det <- matrix(0, Pd, S, dimnames = list(colnames(Xd), sp_names))
  mean_v_per_u <- mean(dat$n_visits_unit)
  for (j in seq_len(S)) {
    frac_seen <- mean(any_seen[, j] > 0)
    # Initial guess: split observed detection probability between psi and p
    psi_init <- min(0.92, max(0.05, sqrt(max(0.005, frac_seen))))
    p_cond <- if (sum(any_seen[, j] > 0) > 0) {
      # Empirical detection rate among confirmed-occupied units
      u_pos <- which(any_seen[, j] > 0)
      v_pos <- which(visit_unit %in% u_pos)
      mean(Y[v_pos, j], na.rm = TRUE)
    } else 0.05
    p_init <- min(0.85, max(0.01, p_cond / max(1.0, 1.0 + 0.5 / mean_v_per_u)))
    B_occ[1L, j] <- stats::qlogis(psi_init)
    B_det[1L, j] <- stats::qlogis(p_init)
  }

  # Priors for REML trait + phylogeny partial pooling
  pm_occ <- matrix(0, Po, S); pp_occ <- matrix(0.15, Po, S); pp_occ[1L, ] <- 0.05
  pm_det <- matrix(0, Pd, S); pp_det <- matrix(0.15, Pd, S); pp_det[1L, ] <- 0.05
  S_zero <- matrix(0, 0L, 0L)
  eb_occ <- NULL; eb_det <- NULL

  # Latent factor containers (start at rank 0)
  U_obs <- matrix(0, max(1L, n_obs), 0L); V_obs <- matrix(0, S, 0L)
  U_sp  <- matrix(0, n_sites, 0L);        V_sp  <- matrix(0, S, 0L)
  A_sp  <- matrix(0, if (!is.null(sp_basis)) ncol(sp_basis$B) else 1L, 0L)
  A_st  <- matrix(0, if (!is.null(B_st_u)) ncol(B_st_u) else 1L, 0L)
  V_st  <- matrix(0, S, 0L)

  # Helper to assemble eta_occ (U_n x S) and eta_det (V_n x S)
  build_eta_occ <- function(Bo = B_occ, Bt = B_time, Us = U_sp, Vs = V_sp, Ast = A_st, Vst = V_st) {
    eo <- Xo_u %*% Bo
    if (use_time) eo <- eo + Bt_u %*% Bt
    if (ncol(Us) > 0L) eo <- eo + Us[u_site, , drop = FALSE] %*% t(Vs)
    if (ncol(Ast) > 0L && !is.null(B_st_u)) eo <- eo + (B_st_u %*% Ast) %*% t(Vst)
    eo
  }
  build_eta_det <- function(Bd = B_det, Bp = B_phen, Uo = U_obs, Vo = V_obs) {
    ed <- Xd %*% Bd
    if (use_phen) ed <- ed + Bp_v %*% Bp
    if (ncol(Uo) > 0L && !is.null(v_obs)) ed <- ed + Uo[v_obs, , drop = FALSE] %*% t(Vo)
    ed
  }

  # Helper for one baseline EM pass (updating covariates, trends, phenology, intercepts, EB)
  em_step <- function(do_eb = FALSE, do_latents = FALSE, glm_steps = 2L) {
    eo <- build_eta_occ()
    ed <- build_eta_det()
    # Joint 2x2 marginalized-likelihood Newton accelerator on intercepts!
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

    est <- occ_estep_cpp(any_seen, Y, st_v, en_v, eo, ed, ncores = ncores)
    tau <- est$tau
    W_det <- tau[visit_unit, , drop = FALSE]

    # (1) Occupancy covariates B_occ
    off_occ <- eo - Xo_u %*% B_occ
    fo <- penalised_glm_cols_cpp(tau, W_occ_ones, off_occ, Xo_u, B_occ,
                                 pm_occ, pp_occ, S_zero, 0.0, 1L, 1.0,
                                 steps = glm_steps, ncores = ncores)
    B_occ <<- fo$B
    eo <- off_occ + Xo_u %*% B_occ

    # (2) Smooth interannual trends B_time (centred per species)
    if (use_time) {
      off_t <- eo - Bt_u %*% B_time
      ft <- penalised_glm_cols_cpp(tau, W_occ_ones, off_t, Bt_u, B_time,
                                   matrix(0, Kt, S), matrix(1e-4, Kt, S),
                                   tb_obj$S, lam_time, 1L, 1.0,
                                   steps = glm_steps, ncores = ncores)
      # Centre trend per species and shift mean into occupancy intercept
      tr_mat <- tb_obj$B %*% ft$B
      tr_mean <- colMeans(tr_mat)
      B_time <<- ft$B
      if (max(abs(tr_mean)) > 1e-8) {
        # Project mean shift cleanly out if B has constant row-sum (B-spline partition of unity)
        if (all(abs(rowSums(tb_obj$B) - 1) < 1e-6)) {
          B_time <<- sweep(B_time, 2L, tr_mean, "-")
          B_occ[1L, ] <<- B_occ[1L, ] + tr_mean
        }
      }
      # Empirical-Bayes update of temporal smoothness penalty lam_time[j]
      for (j in seq_len(S)) {
        bj <- B_time[, j]
        qf <- as.numeric(crossprod(bj, tb_obj$S %*% bj)) + sum(diag(tb_obj$S) * ft$diag_var[, j])
        lam_time[j] <<- max(0.05, min(200, max(1, Kt - 1) / max(1e-4, qf)))
      }
      eo <- build_eta_occ()
    }

    # (3) Detection covariates B_det
    off_det <- ed - Xd %*% B_det
    fd <- penalised_glm_cols_cpp(Y, W_det, off_det, Xd, B_det,
                                 pm_det, pp_det, S_zero, 0.0, 1L, 1.0,
                                 steps = glm_steps, ncores = ncores)
    B_det <<- fd$B
    ed <- off_det + Xd %*% B_det

    # (4) Hierarchical cyclic phenology splines (common + species deviation)
    if (use_phen) {
      off_p <- ed - Bp_v %*% B_phen
      pm_p <- matrix(phen_overall, Kp, S)
      fp <- penalised_glm_cols_cpp(Y, W_det, off_p, Bp_v, B_phen,
                                   pm_p, matrix(1e-4, Kp, S),
                                   phen_obj$S, lam_phen, 1L, 1.0,
                                   steps = glm_steps, ncores = ncores)
      B_phen <<- fp$B
      # Centre phenology curve per species so intercept absorbs baseline detection
      ph_m <- colMeans(phen_obj$B %*% B_phen)
      if (all(abs(rowSums(phen_obj$B) - 1) < 1e-6)) {
        B_phen <<- sweep(B_phen, 2L, ph_m, "-")
        B_det[1L, ] <<- B_det[1L, ] + ph_m
      }
      # Common metacommunity phenology pattern = mean across species
      phen_overall <<- rowMeans(B_phen)
      for (j in seq_len(S)) {
        dj <- B_phen[, j] - phen_overall
        qf <- as.numeric(crossprod(dj, phen_obj$S %*% dj)) + sum(diag(phen_obj$S) * fp$diag_var[, j])
        lam_phen[j] <<- max(0.1, min(150, max(1, Kp - 1) / max(1e-4, qf)))
      }
      ed <- build_eta_det()
    }

    # (5) Latent factors if active
    if (do_latents) {
      if (ncol(U_obs) > 0L && !is.null(v_obs)) {
        sw_o <- grouped_factor_sweep_cpp(Y, W_det, ed, U_obs, V_obs, v_obs,
                                         1L, 1.0, 0.1, 0.1, cycles = 1L, ncores = ncores)
        can_o <- .canon_uv(sw_o$U, sw_o$V)
        U_obs <<- can_o$U; V_obs <<- can_o$V
        ed <- build_eta_det()
      }
      if (ncol(V_sp) > 0L) {
        if (!is.null(B_sp_u) && ncol(A_sp) == ncol(V_sp)) {
          sw_s <- basis_factor_sweep_cpp(tau, W_occ_ones, eo, B_sp_u, A_sp, V_sp,
                                         sp_basis$S, rep(0.5, ncol(A_sp)), 0.1,
                                         1L, 1.0, cycles = 1L, ncores = ncores)
          A_sp <<- sw_s$A; V_sp <<- sw_s$V
          U_sp <<- sp_basis$B %*% A_sp
        } else {
          sw_s <- grouped_factor_sweep_cpp(tau, W_occ_ones, eo, U_sp, V_sp, u_site,
                                           1L, 1.0, 0.1, 0.1, cycles = 1L, ncores = ncores)
          can_s <- .canon_uv(sw_s$U, sw_s$V)
          U_sp <<- can_s$U; V_sp <<- can_s$V
        }
        eo <- build_eta_occ()
      }
      if (ncol(A_st) > 0L && !is.null(B_st_u)) {
        sw_st <- basis_factor_sweep_cpp(tau, W_occ_ones, eo, B_st_u, A_st, V_st,
                                        st_basis$S, rep(1.0, ncol(A_st)), 0.1,
                                        1L, 1.0, cycles = 1L, ncores = ncores)
        A_st <<- sw_st$A; V_st <<- sw_st$V
        eo <- build_eta_occ()
      }
    }

    # (6) REML Trait + Phylogeny partial pooling update
    if (do_eb && partial_pooling && S >= 4L) {
      eb_occ <<- .update_trait_phylo_eb(B_occ, fo$diag_var,
                                        Tr = if (!is.null(dat$traits)) t(dat$traits) else NULL,
                                        C = dat$phylo, estimate_phylo = !is.null(dat$phylo))
      pm_occ <<- eb_occ$prior_mean; pp_occ <<- eb_occ$prior_prec
      eb_det <<- .update_trait_phylo_eb(B_det, fd$diag_var,
                                        Tr = if (!is.null(dat$traits)) t(dat$traits) else NULL,
                                        C = dat$phylo, estimate_phylo = !is.null(dat$phylo))
      pm_det <<- eb_det$prior_mean; pp_det <<- eb_det$prior_prec
    }

    est_end <- occ_estep_cpp(any_seen, Y, st_v, en_v, build_eta_occ(), build_eta_det(), ncores = ncores)
    list(ll = est_end$total_loglik, tau = est_end$tau,
         var_occ = fo$diag_var, var_det = fd$diag_var)
  }

  # ---- STAGE 1: Baseline Occupancy-Detection EM (covariates + phenology + trends) ----
  n_base <- max(6L, min(14L, max_em %/% 2L))
  ll_trace <- numeric(0)
  prev_ll <- -Inf
  for (it in seq_len(n_base)) {
    res <- em_step(do_eb = (it >= 3L && it %% 2L == 1L), do_latents = FALSE,
                   glm_steps = if (it <= 2L) 2L else 1L)
    ll_trace <- c(ll_trace, res$ll)
    if (verbose) message(sprintf("  [Baseline EM %2d] marg_loglik = %.2f", it, res$ll))
    if (it >= 5L && abs(res$ll - prev_ll) / max(1, abs(prev_ll)) < tol) break
    prev_ll <- res$ll
  }
  ll_cur <- utils::tail(ll_trace, 1L)
  tau_cur <- res$tau

  # ---- STAGE 2: Automatic Rank Selection for Observer x Species Latent Factors ----
  obs_rank_trace <- data.frame(k = 0L, loglik = ll_cur, gain = 0, threshold = 0, accepted = TRUE)
  if (!is.null(v_obs) && n_obs >= 4L && max_obs_rank > 0L) {
    max_ko <- min(as.integer(max_obs_rank), n_obs - 2L, S - 1L)
    W_det <- tau_cur[visit_unit, , drop = FALSE]
    ed_base <- build_eta_det()
    p0_det <- stats::plogis(pmax(-15, pmin(15, ed_base)))
    # Observer-level frozen baseline Fisher information W0_obs (n_obs x S)
    W0_obs <- rowsum(W_det * pmax(1e-6, p0_det * (1 - p0_det)), v_obs, reorder = FALSE)
    W0_obs_full <- matrix(0, n_obs, S)
    W0_obs_full[as.integer(rownames(W0_obs)), ] <- W0_obs
    n_obs_eff <- sum(rowSums(W0_obs_full) > 1e-4)

    for (ko in seq_len(max_ko)) {
      ed_c <- build_eta_det()
      pc <- stats::plogis(pmax(-15, pmin(15, ed_c)))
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
                                     1L, 1.0, 0.1, 0.1, cycles = 4L, ncores = ncores)
      can <- .canon_uv(sw$U, sw$V)
      ed_cand <- build_eta_det(Uo = can$U, Vo = can$V)
      # Evaluate EXACT marginalized occupancy log-likelihood gain!
      est_c <- occ_estep_cpp(any_seen, Y, st_v, en_v, build_eta_occ(), ed_cand, ncores = ncores)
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
  }

  # ---- STAGE 3: Automatic Rank Selection for Spatial GP / Site x Species Factors ----
  sp_rank_trace <- data.frame(k = 0L, loglik = ll_cur, gain = 0, threshold = 0, accepted = TRUE)
  if (max_spatial_rank > 0L && n_sites >= 6L) {
    eo_base <- build_eta_occ()
    psi0 <- stats::plogis(.clamp(eo_base, -15, 15))
    # Approximate marginalized Fisher information per site-species cell (Louis-adjusted)
    w_occ_u <- pmax(psi0 * (1 - psi0) - ifelse(any_seen > 0L, 0.0, tau_cur * (1 - tau_cur)), 1e-6)
    dim(w_occ_u) <- dim(eo_base)
    W0_site <- matrix(0, n_sites, S)
    ws_rs <- rowsum(w_occ_u, u_site, reorder = FALSE)
    W0_site[as.integer(rownames(ws_rs)), ] <- ws_rs
    n_site_eff <- sum(rowSums(W0_site) > 1e-4)

    if (!is.null(B_sp_u)) {
      # Smooth B-spline projected spatial GP factors: effective df = M_sp (NOT n_sites!)
      M_sp <- ncol(B_sp_u)
      max_ks <- min(as.integer(max_spatial_rank), M_sp - 1L, S - 1L)
      for (ks in seq_len(max_ks)) {
        eo_c <- build_eta_occ()
        psi_c <- stats::plogis(.clamp(eo_c, -15, 15))
        G_sp <- crossprod(B_sp_u, tau_cur - psi_c)
        sv <- svd(G_sp, nu = 1L, nv = 1L)
        a_new <- sv$u[, 1L] * 0.25
        v_new <- sv$v[, 1L] * 0.25
        Asp_c <- cbind(A_sp, a_new); Vsp_c <- cbind(V_sp, v_new)
        eo_in <- eo_c + (B_sp_u %*% a_new) %*% t(v_new)
        sw <- basis_factor_sweep_cpp(tau_cur, W_occ_ones, eo_in, B_sp_u, Asp_c, Vsp_c,
                                     sp_basis$S, rep(0.5, ncol(Asp_c)), 0.1,
                                     1L, 1.0, cycles = 3L, ncores = ncores)
        U_cand <- sp_basis$B %*% sw$A
        eo_cand <- build_eta_occ(Us = U_cand, Vs = sw$V)
        est_c <- occ_estep_cpp(any_seen, Y, st_v, en_v, eo_cand, build_eta_det(), ncores = ncores)
        gain <- 2 * (est_c$total_loglik - ll_cur)
        kc <- ncol(sw$A)
        u_last_u <- as.numeric(B_sp_u %*% sw$A[, kc])
        S_eng <- sum(w_occ_u * outer(u_last_u^2, sw$V[, kc]^2))
        m_eff_sp <- min(M_sp, max(1, n_site_eff - Po))
        thr <- .jsdm_rank_price(S_eng, m_eff_sp, S, ic = ic, alpha = alpha, n_eff = U_n * S)
        acc <- is.finite(gain) && (gain > thr)
        sp_rank_trace <- rbind(sp_rank_trace, data.frame(k = ks, loglik = est_c$total_loglik,
                                                         gain = gain, threshold = thr, accepted = acc))
        if (verbose) message(sprintf("  [Spatial GP rank %d] gain=%.1f thr=%.1f -> %s",
                                     ks, gain, thr, if (acc) "ACCEPT" else "STOP"))
        if (!acc) break
        A_sp <- sw$A; V_sp <- sw$V; U_sp <- U_cand; ll_cur <- est_c$total_loglik; tau_cur <- est_c$tau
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
        sw <- grouped_factor_sweep_cpp(tau_cur, W_occ_ones, eo_in, Us_c, Vs_c, u_site,
                                       1L, 1.0, 0.1, 0.1, cycles = 4L, ncores = ncores)
        can <- .canon_uv(sw$U, sw$V)
        eo_cand <- build_eta_occ(Us = can$U, Vs = can$V)
        est_c <- occ_estep_cpp(any_seen, Y, st_v, en_v, eo_cand, build_eta_det(), ncores = ncores)
        gain <- 2 * (est_c$total_loglik - ll_cur)
        kc <- ncol(can$U)
        S_eng <- sum(W0_site * outer(can$U[, kc]^2, can$V[, kc]^2))
        thr <- .jsdm_rank_price(S_eng, max(1, n_site_eff - Po), S, ic = ic, alpha = alpha, n_eff = U_n * S)
        acc <- is.finite(gain) && (gain > thr)
        sp_rank_trace <- rbind(sp_rank_trace, data.frame(k = ks, loglik = est_c$total_loglik,
                                                         gain = gain, threshold = thr, accepted = acc))
        if (verbose) message(sprintf("  [Spatial rank %d] gain=%.1f thr=%.1f -> %s",
                                     ks, gain, thr, if (acc) "ACCEPT" else "STOP"))
        if (!acc) break
        U_sp <- can$U; V_sp <- can$V; ll_cur <- est_c$total_loglik; tau_cur <- est_c$tau
      }
    }
  }

  # ---- STAGE 4: Optional Automatic Spatiotemporal B-Spline Latent Factors ----
  st_rank_trace <- data.frame(k = 0L, loglik = ll_cur, gain = 0, threshold = 0, accepted = TRUE)
  if (!is.null(B_st_u) && max_st_rank > 0L) {
    M_st <- ncol(B_st_u)
    max_kst <- min(as.integer(max_st_rank), M_st - 1L, S - 1L)
    eo_base <- build_eta_occ()
    psi0 <- stats::plogis(.clamp(eo_base, -15, 15))
    w_occ_u <- pmax(psi0 * (1 - psi0) - ifelse(any_seen > 0L, 0.0, tau_cur * (1 - tau_cur)), 1e-6)
    dim(w_occ_u) <- dim(eo_base)
    for (kst in seq_len(max_kst)) {
      eo_c <- build_eta_occ()
      psi_c <- stats::plogis(pmax(-15, pmin(15, eo_c)))
      G_st <- crossprod(B_st_u, tau_cur - psi_c)
      sv <- svd(G_st, nu = 1L, nv = 1L)
      a_new <- sv$u[, 1L] * 0.25
      v_new <- sv$v[, 1L] * 0.25
      Ast_c <- cbind(A_st, a_new); Vst_c <- cbind(V_st, v_new)
      eo_in <- eo_c + (B_st_u %*% a_new) %*% t(v_new)
      sw <- basis_factor_sweep_cpp(tau_cur, W_occ_ones, eo_in, B_st_u, Ast_c, Vst_c,
                                   st_basis$S, rep(1.0, ncol(Ast_c)), 0.1,
                                   1L, 1.0, cycles = 3L, ncores = ncores)
      eo_cand <- build_eta_occ(Ast = sw$A, Vst = sw$V)
      est_c <- occ_estep_cpp(any_seen, Y, st_v, en_v, eo_cand, build_eta_det(), ncores = ncores)
      gain <- 2 * (est_c$total_loglik - ll_cur)
      u_st_last <- as.numeric(B_st_u %*% sw$A[, ncol(sw$A)])
      S_eng <- sum(w_occ_u * outer(u_st_last^2, sw$V[, ncol(sw$V)]^2))
      thr <- .jsdm_rank_price(S_eng, min(M_st, U_n), S, ic = ic, alpha = alpha, n_eff = U_n * S)
      acc <- is.finite(gain) && (gain > thr)
      st_rank_trace <- rbind(st_rank_trace, data.frame(k = kst, loglik = est_c$total_loglik,
                                                       gain = gain, threshold = thr, accepted = acc))
      if (!acc) break
      A_st <- sw$A; V_st <- sw$V; ll_cur <- est_c$total_loglik; tau_cur <- est_c$tau
    }
  }

  # ---- STAGE 5: Joint Polish EM Across All Active Components ----
  n_pol <- max(5L, max_em - length(ll_trace))
  prev_ll <- ll_cur
  for (it in seq_len(n_pol)) {
    res <- em_step(do_eb = (it %% 2L == 1L), do_latents = TRUE, glm_steps = 1L)
    ll_trace <- c(ll_trace, res$ll)
    if (verbose) message(sprintf("  [Joint EM %2d] marg_loglik = %.2f", it, res$ll))
    if (it >= 4L && abs(res$ll - prev_ll) / max(1, abs(prev_ll)) < tol) break
    prev_ll <- res$ll
  }
  ll_final <- utils::tail(ll_trace, 1L)
  eo_final <- build_eta_occ()
  ed_final <- build_eta_det()
  est_final <- occ_estep_cpp(any_seen, Y, st_v, en_v, eo_final, ed_final, ncores = ncores)

  # Compute spatial GP + unstructured site variance decomposition
  k_sp <- ncol(V_sp); k_obs <- ncol(U_obs); k_st <- ncol(A_st)
  U_str <- NULL; U_unstr <- NULL; A_sp_out <- NULL; spatial_signal <- numeric(0)
  if (k_sp > 0L && !is.null(sp_basis) && ncol(A_sp) == k_sp) {
    # Normalise spatial basis factors to unit RMS on visited sites
    vis_sites <- sort(unique(u_site))
    U_str <- sp_basis$B %*% A_sp
    rms <- sqrt(pmax(1e-12, colMeans(U_str[vis_sites, , drop = FALSE]^2)))
    A_sp_out <- sweep(A_sp, 2L, rms, "/")
    U_str <- sweep(U_str, 2L, rms, "/")
    V_sp <- sweep(V_sp, 2L, rms, "*")
    U_sp <- U_str
    # Estimate residual unstructured site-level variance fraction along V_sp
    psi_f <- stats::plogis(.clamp(eo_final, -15, 15))
    res_s <- rowsum(est_final$tau - psi_f, u_site, reorder = FALSE)
    w_s <- rowsum(pmax(psi_f * (1 - psi_f), 1e-4), u_site, reorder = FALSE)
    s_ids <- as.integer(rownames(res_s))
    U_unstr <- matrix(0, n_sites, k_sp)
    spatial_signal <- numeric(k_sp)
    for (d in seq_len(k_sp)) {
      vd <- V_sp[, d]
      num_s <- as.numeric(res_s %*% vd)
      den_s <- as.numeric(w_s %*% (vd^2)) + 1.0
      U_unstr[s_ids, d] <- num_s / den_s
      v_str <- stats::var(U_str[vis_sites, d])
      v_un  <- stats::var(U_unstr[vis_sites, d])
      spatial_signal[d] <- min(1, max(0, v_str / max(1e-12, v_str + v_un)))
    }
  } else {
    A_sp_out <- NULL
  }

  # ---- STAGE 6: Exact Marginalized Observed-Info (Louis) + Site-Clustered Sandwich CIs ----
  prec_o_ci <- if (partial_pooling) pp_occ else matrix(1e-4, Po, S)
  prec_d_ci <- if (partial_pooling) pp_det else matrix(1e-4, Pd, S)
  ci_res <- occ_sandwich_cov_cpp(any_seen, Y, st_v, en_v, u_site, n_sites,
                                 Xo_u, Xd, eo_final, ed_final,
                                 prec_o_ci, prec_d_ci, ncores = ncores)

  # Name all outputs cleanly
  dimnames(B_occ) <- dimnames(ci_res$se_obs_occ) <- dimnames(ci_res$se_sand_occ) <- list(colnames(Xo_site), sp_names)
  dimnames(B_det) <- dimnames(ci_res$se_obs_det) <- dimnames(ci_res$se_sand_det) <- list(colnames(Xd), sp_names)
  if (k_sp > 0L) { colnames(U_sp) <- colnames(V_sp) <- paste0("SpLV", seq_len(k_sp)); rownames(V_sp) <- sp_names }
  if (k_obs > 0L) { colnames(U_obs) <- colnames(V_obs) <- paste0("ObsLV", seq_len(k_obs)); rownames(V_obs) <- sp_names }
  if (k_st > 0L) { colnames(A_st) <- colnames(V_st) <- paste0("StLV", seq_len(k_st)); rownames(V_st) <- sp_names }

  # Compute temporal trend matrix (n_years x S) and phenology matrix (n_weeks x S)
  trends_mat <- if (use_time) {
    m <- tb_obj$B %*% B_time
    colnames(m) <- sp_names; rownames(m) <- paste0("Year", seq_len(n_years))
    m
  } else NULL
  phen_mat <- if (use_phen) {
    m <- phen_obj$B %*% B_phen
    colnames(m) <- sp_names; rownames(m) <- paste0("Week", seq_len(nrow(m)))
    m
  } else NULL

  # Residual interspecific correlation matrices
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
    beta = B_occ,
    se_obs = ci_res$se_obs_occ,
    se_sand = ci_res$se_sand_occ,
    cov_obs = array(ci_res$cov_occ, dim = c(Po, Po, S)),
    cov_sand = array(ci_res$cov_sand_occ, dim = c(Po, Po, S)),
    beta_det = B_det,
    se_obs_det = ci_res$se_obs_det,
    se_sand_det = ci_res$se_sand_det,
    G = if (!is.null(eb_occ)) eb_occ$G else NULL,
    G_se = if (!is.null(eb_occ)) eb_occ$G_se else NULL,
    G_det = if (!is.null(eb_det)) eb_det$G else NULL,
    G_det_se = if (!is.null(eb_det)) eb_det$G_se else NULL,
    phylo_signal = if (!is.null(eb_occ) && !is.null(dat$phylo)) eb_occ$rho else NA_real_,
    phylo_signal_det = if (!is.null(eb_det) && !is.null(dat$phylo)) eb_det$rho else NA_real_,
    k = k_sp, k_spatial = k_sp, k_obs = k_obs, k_st = k_st,
    U = U_sp, V = V_sp,
    U_spatial_str = U_str, U_spatial_unstr = U_unstr,
    A_spatial = A_sp_out, spatial_basis = sp_basis, spatial_signal = spatial_signal,
    U_obs = U_obs, V_obs = V_obs,
    A_st = A_st, V_st = V_st, st_basis = st_basis,
    temporal_basis = tb_obj, B_time = B_time, temporal_trends = trends_mat,
    phenology_basis = phen_obj, B_phen = B_phen, phenology = phen_mat,
    phenology_overall = if (use_phen) as.numeric(phen_obj$B %*% phen_overall) else NULL,
    R_sp = mk_cor(V_sp),
    R_obs = mk_cor(V_obs),
    R_st = mk_cor(V_st),
    eta_occ = eo_final, psi = stats::plogis(eo_final),
    eta_det = ed_final, p_det = stats::plogis(ed_final),
    tau = est_final$tau,
    loglik = ll_final,
    loglik_species = est_final$loglik_species,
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
