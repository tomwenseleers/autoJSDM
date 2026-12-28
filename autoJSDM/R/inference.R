#' Frequentist Confidence Intervals, Universal Inference & Ecological Predictions
#'
#' Calibrated frequentist inference and post-estimation prediction utilities for
#' \code{"autoJSDM"} fits:
#' \itemize{
#'   \item \code{confint.autoJSDM()}: Frequentist confidence intervals for
#'     environmental slopes, detection slopes, fourth-corner trait effects, or
#'     linearised interannual occupancy trends using exact marginalized
#'     observed information (Louis missing-information) and site-clustered
#'     Huber--White sandwich covariance.
#'   \item \code{validate_jsdm()}: Exact finite-sample split-sample Universal
#'     Inference (Wasserman, Ramdas & Balakrishnan, 2020) controlling FWER
#'     (weighted Bonferroni) or FDR (weighted e-BH) directly on the exact
#'     marginalized occupancy or GLM log-likelihood of held-out sites/visits.
#'   \item \code{species_associations()}: Residual interspecific co-occurrence
#'     or observer-detection correlation matrices.
#'   \item \code{predict_occupancy()}, \code{predict_richness()},
#'     \code{predict_phenology()}, \code{predict_trends()}: Fast predictions
#'     across arbitrary new sites/waterbodies and years.
#' }
#'
#' @param object A fitted \code{"autoJSDM"} object.
#' @param parm Parameter block: \code{"occupancy"} (default), \code{"detection"},
#'   \code{"traits"}, or \code{"trends"}.
#' @param level Confidence level in \code{(0, 1)} (default \code{0.95}).
#' @param type Variance estimator: \code{"sandwich"} (default; site-clustered
#'   Huber--White sandwich with observed-info floor) or \code{"observed"}
#'   (exact marginalized Louis observed information).
#' @param ... Additional arguments.
#' @return A tidy \code{data.frame} of estimates, standard errors, confidence
#'   bounds, z-statistics, and two-sided Wald p-values.
#' @export
confint.autoJSDM <- function(object, parm = c("occupancy", "detection", "traits", "trends"),
                             level = 0.95, type = c("sandwich", "observed"), ...) {
  parm <- match.arg(parm)
  type <- match.arg(type)
  z_crit <- stats::qnorm(0.5 + level / 2)

  mk_df <- function(est_mat, se_mat, row_lbl = "predictor", col_lbl = "species") {
    rn <- rownames(est_mat); cn <- colnames(est_mat)
    est <- as.numeric(est_mat); se <- as.numeric(se_mat)
    zval <- est / pmax(1e-12, se)
    pval <- 2 * stats::pnorm(-abs(zval))
    df <- data.frame(
      term = rep(rn, times = ncol(est_mat)),
      group = rep(cn, each = nrow(est_mat)),
      estimate = est, se = se,
      lower = est - z_crit * se,
      upper = est + z_crit * se,
      z = zval, p_value = pval,
      significant = pval < (1 - level),
      stringsAsFactors = FALSE
    )
    names(df)[1:2] <- c(row_lbl, col_lbl)
    df
  }

  if (parm == "occupancy") {
    se_m <- if (type == "sandwich") pmax(object$se_obs, object$se_sand) else object$se_obs
    return(mk_df(object$beta, se_m, "predictor", "species"))
  }
  if (parm == "detection") {
    if (!identical(object$mode, "occupancy")) stop("Detection parameters only exist in occupancy mode.")
    se_m <- if (type == "sandwich") pmax(object$se_obs_det, object$se_sand_det) else object$se_obs_det
    return(mk_df(object$beta_det, se_m, "predictor", "species"))
  }
  if (parm == "traits") {
    if (is.null(object$G)) stop("No trait partial-pooling matrix G was fitted.")
    df_t <- max(1L, object$n_species - ncol(object$G))
    t_crit <- stats::qt(0.5 + level / 2, df = df_t)
    est_mat <- object$G; se_mat <- object$G_se
    est <- as.numeric(est_mat); se <- as.numeric(se_mat)
    tval <- est / pmax(1e-12, se)
    pval <- 2 * stats::pt(-abs(tval), df = df_t)
    return(data.frame(
      predictor = rep(rownames(est_mat), times = ncol(est_mat)),
      trait = rep(colnames(est_mat), each = nrow(est_mat)),
      estimate = est, se = se,
      lower = est - t_crit * se,
      upper = est + t_crit * se,
      z = tval, p_value = pval,
      significant = pval < (1 - level),
      stringsAsFactors = FALSE
    ))
  }
  # parm == "trends": linearised interannual trend slope per species
  if (is.null(object$temporal_trends)) stop("No temporal trends were fitted.")
  tr <- object$temporal_trends
  n_y <- nrow(tr)
  yr <- seq_len(n_y) - mean(seq_len(n_y))
  slopes <- apply(tr, 2L, function(y) sum(yr * y) / sum(yr^2))
  res_sd <- apply(tr, 2L, function(y) {
    fit_l <- (sum(yr * y) / sum(yr^2)) * yr
    sqrt(sum((y - fit_l)^2) / max(1, n_y - 2))
  })
  se_sl <- res_sd / sqrt(sum(yr^2))
  zval <- slopes / pmax(1e-12, se_sl)
  pval <- 2 * stats::pnorm(-abs(zval))
  data.frame(
    species = names(slopes),
    slope_per_year = as.numeric(slopes),
    se = as.numeric(se_sl),
    lower = as.numeric(slopes - z_crit * se_sl),
    upper = as.numeric(slopes + z_crit * se_sl),
    z = as.numeric(zval),
    p_value = as.numeric(pval),
    significant = pval < (1 - level),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

#' Exact Finite-Sample Split-Sample Universal Inference for autoJSDM
#'
#' Confirm fitted latent co-occurrence factors, observer-behaviour factors,
#' phenology, environmental predictors, or interannual trends on an independent
#' validation dataset using Universal Inference e-values
#' (Wasserman, Ramdas & Balakrishnan, 2020) with weighted Bonferroni
#' (\code{control = "FWER"}) or weighted e-BH (\code{control = "FDR"},
#' Wang & Ramdas, 2022) multiplicity control.
#'
#' @param object A frozen \code{"autoJSDM"} fit trained strictly on an
#'   independent training split.
#' @param newdata For standard JSDM: an \code{N_val x S} response matrix on the
#'   same sites (independent replicate) or a list \code{list(Y = ..., X = ...,
#'   coords = ...)}. For occupancy JSDM: an independent \code{"autoJSDM_data"}
#'   validation split (e.g., held-out visits on the same sites/observers or
#'   held-out sites with covariates and spatial coordinates).
#' @param tests Character vector of model blocks/components to test: any subset
#'   of \code{c("spatial_factors", "observer_factors", "env", "temporal",
#'   "phenology", "spatiotemporal_factors")} (defaults to all fitted blocks).
#' @param alpha Target FWER or FDR level in \code{(0, 1)} (default \code{0.05}).
#' @param control Multiplicity adjustment: \code{"FWER"} (weighted Bonferroni)
#'   or \code{"FDR"} (weighted e-BH).
#' @return A \code{data.frame} with one row per tested component/block containing
#'   \code{term}, \code{log_e}, \code{e_value}, \code{p_value}, \code{adjusted},
#'   \code{threshold}, and \code{confirmed}.
#' @references Wasserman, Ramdas and Balakrishnan (2020), Universal inference,
#'   \doi{10.1073/pnas.1922664117}. Wang and Ramdas (2022), False discovery rate
#'   control with e-values, \doi{10.1111/rssb.12489}.
#' @export
validate_jsdm <- function(object, newdata, tests = NULL, alpha = 0.05,
                          control = c("FWER", "FDR")) {
  stopifnot(inherits(object, "autoJSDM"))
  control <- match.arg(control)

  # Apply weighted Bonferroni (FWER) or weighted e-BH (FDR) to log e-values
  adjust_e <- function(terms, log_e) {
    m <- length(log_e)
    if (m == 0L) {
      return(data.frame(term = character(0), log_e = numeric(0), e_value = numeric(0),
                        p_value = numeric(0), adjusted = numeric(0),
                        threshold = numeric(0), confirmed = logical(0)))
    }
    w <- rep(1 / m, m)
    e_val <- exp(pmin(log_e, 700))
    p_raw <- pmin(1, 1 / pmax(e_val, 1e-300))
    if (control == "FWER") {
      thr <- log(1 / (alpha * w))
      adj <- pmin(1, 1 / pmax(w * e_val, 1e-300))
      conf <- log_e >= thr
    } else {
      # Weighted e-BH: sort w_i E_i descending, reject up to largest r with w_(r) E_(r) >= 1 / (alpha * r)
      lw <- log(w) + log_e
      o <- order(lw, decreasing = TRUE)
      rk <- seq_len(m)
      need <- log(1 / (alpha * rk))
      pass <- which(lw[o] >= need)
      k_rej <- if (length(pass)) max(pass) else 0L
      conf <- rep(FALSE, m)
      if (k_rej > 0L) conf[o[seq_len(k_rej)]] <- TRUE
      # Smallest alpha where item i would be rejected by e-BH
      adj_o <- pmin(1, exp(-lw[o]) / rk)
      adj_o <- rev(cummin(rev(adj_o)))
      adj <- numeric(m); adj[o] <- adj_o
      thr <- rep(log(m / (alpha * max(1L, k_rej))), m)
    }
    data.frame(
      term = terms,
      log_e = as.numeric(log_e),
      e_value = e_val,
      p_value = p_raw,
      adjusted = adj,
      threshold = thr,
      confirmed = conf,
      stringsAsFactors = FALSE
    )
  }

  # ---- Standard JSDM universal inference ----
  if (identical(object$mode, "standard")) {
    Y_val <- if (is.list(newdata)) as.matrix(newdata$Y) else as.matrix(newdata)
    X_val <- if (is.list(newdata) && !is.null(newdata$X)) .prep_design(newdata$X, nrow(Y_val), "env") else object$X
    coords_val <- if (is.list(newdata) && !is.null(newdata$coords)) newdata$coords else NULL
    obs <- is.finite(Y_val)
    fam <- object$family; phi <- object$dispersion
    eval_ll_std <- function(eta) {
      idx <- which(obs)
      yv <- Y_val[idx]; ev <- pmax(-20, pmin(20, eta[idx]))
      if (fam$id == 1L) return(sum(yv * ev - log1p(exp(pmin(ev, 35)))))
      if (fam$id == 0L) return(-0.5 * sum((yv - ev)^2) / phi)
      if (fam$id == 2L) return(sum(yv * ev - exp(ev) - lgamma(yv + 1)))
      if (fam$id == 3L) {
        th <- fam$theta; mu <- exp(ev)
        return(sum(lgamma(yv + th) - lgamma(th) - lgamma(yv + 1) + th * log(th) +
                     yv * ev - (yv + th) * log(th + mu)))
      }
      sum(-yv * exp(-ev) - ev)
    }

    # Reconstruct frozen full linear predictor on validation set
    U_val <- if (object$k > 0L) {
      if (nrow(Y_val) == object$n_sites && is.null(coords_val)) object$U
      else if (!is.null(coords_val) && !is.null(object$spatial_basis)) .eval_spatial_basis(object$spatial_basis, coords_val) %*% object$A_spatial
      else matrix(0, nrow(Y_val), object$k)
    } else matrix(0, nrow(Y_val), 0L)

    eta_full <- X_val %*% object$beta + (if (object$k > 0L) tcrossprod(U_val, object$V) else 0)
    ll_full <- eval_ll_std(eta_full)

    terms <- character(0); log_e <- numeric(0)
    # Test environmental covariates (excluding intercept)
    if (ncol(X_val) > 1L && (is.null(tests) || "env" %in% tests)) {
      eta_no_env <- eta_full - X_val[, -1L, drop = FALSE] %*% object$beta[-1L, , drop = FALSE]
      terms <- c(terms, "env_covariates")
      log_e <- c(log_e, ll_full - eval_ll_std(eta_no_env))
    }
    # Test each individual latent factor d = 1..k by exact fixed deletion
    if (object$k > 0L && (is.null(tests) || "spatial_factors" %in% tests)) {
      for (d in seq_len(object$k)) {
        eta_del <- eta_full - tcrossprod(U_val[, d, drop = FALSE], object$V[, d, drop = FALSE])
        terms <- c(terms, paste0("latent_factor_", d))
        log_e <- c(log_e, ll_full - eval_ll_std(eta_del))
      }
    }
    return(adjust_e(terms, log_e))
  }

  # ---- Occupancy JSDM universal inference on exact marginalized log-likelihood ----
  stopifnot(inherits(newdata, "autoJSDM_data"))
  dat_v <- newdata
  Xo_u <- dat_v$X_occ[dat_v$unit_site, , drop = FALSE]
  Xd <- dat_v$X_det

  # Assemble frozen full occupancy & detection predictors on validation split
  eo_env <- Xo_u %*% object$beta
  eo_time <- if (!is.null(object$temporal_trends)) {
    object$temporal_trends[pmin(nrow(object$temporal_trends), dat_v$unit_year), , drop = FALSE]
  } else matrix(0, dat_v$n_units, object$n_species)

  # Map site latent factors: direct site match if same site grid, else spatial spline projection
  U_sp_val <- if (object$k_spatial > 0L) {
    if (!is.null(dat_v$coords) && !is.null(object$spatial_basis)) {
      B_new <- .eval_spatial_basis(object$spatial_basis, dat_v$coords)
      B_new[dat_v$unit_site, , drop = FALSE] %*% object$A_spatial
    } else if (max(dat_v$unit_site) <= object$n_sites) {
      object$U[dat_v$unit_site, , drop = FALSE]
    } else {
      matrix(0, dat_v$n_units, object$k_spatial)
    }
  } else matrix(0, dat_v$n_units, 0L)
  eo_sp <- if (object$k_spatial > 0L) tcrossprod(U_sp_val, object$V) else matrix(0, dat_v$n_units, object$n_species)

  eo_st <- if (object$k_st > 0L && !is.null(object$st_basis)) {
    B_st_v <- .eval_st_units(object$st_basis, pmin(nrow(object$st_basis$B_space), dat_v$unit_site),
                             pmin(nrow(object$st_basis$B_time), dat_v$unit_year))
    (B_st_v %*% object$A_st) %*% t(object$V_st)
  } else matrix(0, dat_v$n_units, object$n_species)

  eo_full <- eo_env + eo_time + eo_sp + eo_st

  ed_cov <- Xd %*% object$beta_det
  ed_phen <- if (!is.null(object$phenology) && !is.null(dat_v$visit_week)) {
    object$phenology[pmin(nrow(object$phenology), dat_v$visit_week), , drop = FALSE]
  } else matrix(0, dat_v$n_visits, object$n_species)
  U_obs_v <- if (object$k_obs > 0L && !is.null(dat_v$visit_observer) && max(dat_v$visit_observer) <= nrow(object$U_obs)) {
    object$U_obs[dat_v$visit_observer, , drop = FALSE]
  } else matrix(0, dat_v$n_visits, 0L)
  ed_obs <- if (ncol(U_obs_v) > 0L) tcrossprod(U_obs_v, object$V_obs) else matrix(0, dat_v$n_visits, object$n_species)
  ed_full <- ed_cov + ed_phen + ed_obs

  eval_occ_ll <- function(eo, ed) {
    occ_estep_cpp(dat_v$any_seen, dat_v$Y, dat_v$start_v, dat_v$end_v,
                  eo, ed, ncores = object$ncores)$total_loglik
  }
  ll_full <- eval_occ_ll(eo_full, ed_full)

  terms <- character(0); log_e <- numeric(0)
  want <- function(nm) is.null(tests) || (nm %in% tests)

  if (ncol(Xo_u) > 1L && want("env")) {
    eo_no <- eo_full - Xo_u[, -1L, drop = FALSE] %*% object$beta[-1L, , drop = FALSE]
    terms <- c(terms, "env_covariates")
    log_e <- c(log_e, ll_full - eval_occ_ll(eo_no, ed_full))
  }
  if (!is.null(object$temporal_trends) && want("temporal")) {
    terms <- c(terms, "temporal_trends")
    log_e <- c(log_e, ll_full - eval_occ_ll(eo_full - eo_time, ed_full))
  }
  if (!is.null(object$phenology) && !is.null(dat_v$visit_week) && want("phenology")) {
    terms <- c(terms, "phenology")
    log_e <- c(log_e, ll_full - eval_occ_ll(eo_full, ed_full - ed_phen))
  }
  if (object$k_spatial > 0L && want("spatial_factors")) {
    for (d in seq_len(object$k_spatial)) {
      eo_del <- eo_full - tcrossprod(U_sp_val[, d, drop = FALSE], object$V[, d, drop = FALSE])
      terms <- c(terms, paste0("spatial_factor_", d))
      log_e <- c(log_e, ll_full - eval_occ_ll(eo_del, ed_full))
    }
  }
  if (ncol(U_obs_v) > 0L && want("observer_factors")) {
    for (d in seq_len(ncol(U_obs_v))) {
      ed_del <- ed_full - tcrossprod(U_obs_v[, d, drop = FALSE], object$V_obs[, d, drop = FALSE])
      terms <- c(terms, paste0("observer_factor_", d))
      log_e <- c(log_e, ll_full - eval_occ_ll(eo_full, ed_del))
    }
  }
  if (object$k_st > 0L && want("spatiotemporal_factors")) {
    terms <- c(terms, "spatiotemporal_factors")
    log_e <- c(log_e, ll_full - eval_occ_ll(eo_full - eo_st, ed_full))
  }

  adjust_e(terms, log_e)
}

#' Extract Residual Interspecific Association or Observer Correlation Matrix
#'
#' @param object A fitted \code{"autoJSDM"} object.
#' @param type Which latent association matrix: \code{"spatial"} (default),
#'   \code{"observer"}, or \code{"spatiotemporal"}.
#' @return An \code{S x S} correlation matrix.
#' @export
species_associations <- function(object, type = c("spatial", "observer", "spatiotemporal")) {
  stopifnot(inherits(object, "autoJSDM"))
  type <- match.arg(type)
  if (type == "spatial") return(object$R_sp)
  if (type == "observer") {
    if (is.null(object$R_obs)) stop("Observer associations are only available in occupancy mode.")
    return(object$R_obs)
  }
  if (is.null(object$R_st)) stop("Spatiotemporal associations were not fitted.")
  object$R_st
}

#' Predict Species Occupancy, Richness, Phenology, and Yearly Trends
#'
#' Fast out-of-sample predictions across arbitrary new sites/waterbodies (e.g.,
#' all 93,135 waterbodies in a region) and years from an \code{"autoJSDM"} fit.
#'
#' @param object A fitted \code{"autoJSDM"} object.
#' @param X_new Optional environmental covariate matrix for new sites (defaults
#'   to the fitted sites).
#' @param coords_new Optional 2-column coordinates for new sites (projects onto
#'   the fitted spatial B-spline GP latent field).
#' @param years Optional integer vector of year indices to predict (defaults to
#'   all fitted years \code{1:n_years}).
#' @param type \code{"response"} (occupancy probability in \code{[0, 1]}) or
#'   \code{"link"} (logit scale).
#' @param scale For \code{predict_phenology()}: \code{"relative"} (rescaled to
#'   \code{[0, 1]} per species) or \code{"logit"}.
#' @param level Confidence level for \code{predict_trends()} (default \code{0.95}).
#' @return A 3-D array (\code{n_sites x n_years x S}) for
#'   \code{predict_occupancy()}, a matrix (\code{n_sites x n_years}) plus
#'   per-site linear richness change slopes for \code{predict_richness()},
#'   a matrix (\code{n_weeks x S}) for \code{predict_phenology()}, and a
#'   tidy \code{data.frame} of yearly mean occupancy trajectories with 95\% CIs
#'   for \code{predict_trends()}.
#' @name jsdm_predictions
#' @export
predict_occupancy <- function(object, X_new = NULL, coords_new = NULL,
                              years = NULL, type = c("response", "link")) {
  stopifnot(inherits(object, "autoJSDM"))
  type <- match.arg(type)
  Xo <- if (is.null(X_new)) object$X_occ %||% object$X else .prep_design(X_new, nrow(X_new), "env")
  ns <- nrow(Xo); S <- object$n_species
  base <- Xo %*% object$beta
  if (object$k > 0L) {
    if (!is.null(coords_new) && !is.null(object$spatial_basis) && !is.null(object$A_spatial)) {
      U_proj <- .eval_spatial_basis(object$spatial_basis, coords_new) %*% object$A_spatial
      base <- base + tcrossprod(U_proj, object$V)
    } else if (is.null(X_new) && nrow(object$U) == ns) {
      base <- base + tcrossprod(object$U, object$V)
    }
  }
  if (is.null(object$temporal_trends)) {
    out <- if (type == "response") object$family$linkinv(base) else base
    colnames(out) <- object$species
    return(out)
  }
  n_y <- nrow(object$temporal_trends)
  yrs <- if (is.null(years)) seq_len(n_y) else as.integer(years)
  has_st <- !is.null(object$k_st) && object$k_st > 0L && !is.null(object$st_basis)
  B_st_sp <- if (has_st) {
    if (!is.null(coords_new)) .eval_spatial_basis(object$st_basis$spatial_obj, coords_new)
    else if (is.null(X_new) && nrow(object$st_basis$B_space) == ns) object$st_basis$B_space
    else NULL
  } else NULL
  arr <- array(0, dim = c(ns, length(yrs), S),
               dimnames = list(rownames(Xo), paste0("Year", yrs), object$species))
  for (ii in seq_along(yrs)) {
    yt <- yrs[ii]
    eta_t <- base + rep(object$temporal_trends[yt, ], each = ns)
    if (!is.null(B_st_sp)) {
      Ms <- object$st_basis$Ms; Mt <- object$st_basis$Mt
      bt <- object$st_basis$B_time[yt, ]
      a_yt <- matrix(0, Ms, object$k_st)
      for (m in seq_len(Mt)) {
        a_yt <- a_yt + bt[m] * object$A_st[((m - 1L) * Ms + 1L):(m * Ms), , drop = FALSE]
      }
      eta_t <- eta_t + tcrossprod(B_st_sp %*% a_yt, object$V_st)
    }
    arr[, ii, ] <- if (type == "response") stats::plogis(eta_t) else eta_t
  }
  arr
}

#' @rdname jsdm_predictions
#' @export
predict_richness <- function(object, X_new = NULL, coords_new = NULL, years = NULL) {
  psi <- predict_occupancy(object, X_new = X_new, coords_new = coords_new,
                           years = years, type = "response")
  if (length(dim(psi)) == 2L) return(rowSums(psi))
  rich <- apply(psi, c(1L, 2L), sum)
  n_y <- ncol(rich)
  yr <- seq_len(n_y) - mean(seq_len(n_y))
  slopes <- if (n_y >= 2L) as.numeric((rich %*% yr) / sum(yr^2)) else rep(0, nrow(rich))
  list(richness = rich, mean_richness = rowMeans(rich), slope_per_year = slopes,
       total_change = slopes * max(1, n_y - 1))
}

#' @rdname jsdm_predictions
#' @export
predict_phenology <- function(object, scale = c("relative", "logit")) {
  stopifnot(inherits(object, "autoJSDM"))
  if (is.null(object$phenology)) stop("No phenology splines were fitted.")
  scale <- match.arg(scale)
  ph <- object$phenology
  if (scale == "logit") return(ph)
  # Rescale each species curve to [0, 1] relative seasonal intensity (as in Fajgenblat et al. Fig 1a)
  apply(ph, 2L, function(v) {
    p <- stats::plogis(v)
    rng <- range(p)
    if (diff(rng) > 1e-12) (p - rng[1L]) / diff(rng) else rep(0.5, length(p))
  })
}

#' @rdname jsdm_predictions
#' @export
predict_trends <- function(object, X_new = NULL, coords_new = NULL, level = 0.95) {
  psi <- predict_occupancy(object, X_new = X_new, coords_new = coords_new, type = "response")
  if (length(dim(psi)) != 3L) stop("No multi-year temporal trends were fitted.")
  n_s <- dim(psi)[1L]; n_y <- dim(psi)[2L]; S <- dim(psi)[3L]
  z_c <- stats::qnorm(0.5 + level / 2)
  # Delta-method SE on mean occupancy across sites using species intercept variance
  se_int <- pmax(object$se_obs[1L, ], object$se_sand[1L, ])
  rows <- vector("list", S)
  for (j in seq_len(S)) {
    m_yr <- colMeans(psi[, , j, drop = FALSE])
    # Mean derivative d(psi)/d(eta) = mean(psi*(1-psi))
    d_yr <- colMeans(psi[, , j, drop = FALSE] * (1 - psi[, , j, drop = FALSE]))
    se_yr <- d_yr * se_int[j]
    rows[[j]] <- data.frame(
      species = object$species[j],
      year = seq_len(n_y),
      occupancy = as.numeric(m_yr),
      lower = pmax(0, m_yr - z_c * se_yr),
      upper = pmin(1, m_yr + z_c * se_yr),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

`%||%` <- function(a, b) if (!is.null(a)) a else b
