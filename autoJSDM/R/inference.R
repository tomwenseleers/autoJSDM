# Exact 9-point standard-normal Gauss-Hermite nodes & weights for marginal occupancy predictions
.GH9_X <- c(
  -4.5127458633997804, -3.2054290028564667, -2.0768479786778289,
  -1.0232556637891333,  0.0,                 1.0232556637891333,
   2.0768479786778289,  3.2054290028564667,  4.5127458633997804
)
.GH9_W <- exp(c(
  -10.708870204632025, -5.882021500687645, -2.997405537375062,
  -1.410187531480125,  -0.90054237490601385, -1.410187531480125,
  -2.997405537375062,  -5.882021500687645, -10.708870204632025
))

# Marginal E_{r ~ N(0, sw^2)}[plogis(eta + r)] columnwise across matrix eta (n x S)
.marginal_plogis <- function(eta, sigma_w) {
  if (is.null(sigma_w) || all(sigma_w <= 1e-8)) return(stats::plogis(eta))
  out <- matrix(0, nrow(eta), ncol(eta), dimnames = dimnames(eta))
  for (j in seq_len(ncol(eta))) {
    sw <- sigma_w[j]
    if (!is.finite(sw) || sw <= 1e-8) {
      out[, j] <- stats::plogis(eta[, j])
    } else {
      acc <- numeric(nrow(eta))
      ej <- eta[, j]
      for (q in seq_along(.GH9_X)) acc <- acc + .GH9_W[q] * stats::plogis(ej + sw * .GH9_X[q])
      out[, j] <- acc
    }
  }
  out
}

#' Split Opportunistic Checklist Data into Independent Training & Validation Sets
#'
#' Creates clean training and validation \code{"autoJSDM_data"} objects for
#' exact finite-sample split-sample Universal Inference (\code{\link{validate_jsdm}}).
#' Defaults to \code{by = "site"} (holding out entire sites/waterbodies so
#' latent presences \eqn{z_{u,j}} and site random effects \eqn{r_{s,j}} are
#' strictly independent between splits, which is required for valid testing of
#' ecological occupancy hypotheses).
#'
#' @param dat An \code{"autoJSDM_data"} object created by
#'   \code{\link{prep_opportunistic_data}}.
#' @param frac_train Fraction of sites (or visits) assigned to training
#'   (default \code{0.75}).
#' @param by Split granularity: \code{"site"} (default; strictly independent
#'   waterbodies/sites, required for occupancy hypotheses) or \code{"visit"}
#'   (valid only for visit-level detection hypotheses such as phenology or
#'   observer effects).
#' @param seed Optional integer RNG seed.
#' @return A list with elements \code{train}, \code{val}, \code{by},
#'   \code{train_sites}, and \code{val_sites}.
#' @example examples/split_opportunistic_data.R
#' @export
split_opportunistic_data <- function(dat, frac_train = 0.75,
                                     by = c("site", "visit"), seed = NULL) {
  stopifnot(inherits(dat, "autoJSDM_data"))
  by <- match.arg(by)
  if (!is.null(seed)) set.seed(seed)

  visit_unit <- rep.int(seq_len(dat$n_units), dat$n_visits_unit)
  v_site <- dat$unit_site[visit_unit]
  v_year <- dat$unit_year[visit_unit]

  if (by == "site") {
    vis_sites <- sort(unique(dat$unit_site))
    n_tr_s <- max(2L, min(length(vis_sites) - 1L, floor(frac_train * length(vis_sites))))
    tr_sites <- sort(sample(vis_sites, n_tr_s))
    va_sites <- setdiff(vis_sites, tr_sites)
    idx_tr <- which(v_site %in% tr_sites)
    idx_va <- which(v_site %in% va_sites)
  } else {
    n_tr_v <- max(2L, min(dat$n_visits - 1L, floor(frac_train * dat$n_visits)))
    idx_tr <- sort(sample.int(dat$n_visits, n_tr_v))
    idx_va <- setdiff(seq_len(dat$n_visits), idx_tr)
    tr_sites <- sort(unique(v_site[idx_tr]))
    va_sites <- sort(unique(v_site[idx_va]))
  }

  mk_sub <- function(idx) {
    Xo_in <- if (ncol(dat$X_occ) > 1L) dat$X_occ[, -1L, drop = FALSE] else NULL
    Xd_in <- if (ncol(dat$X_det) > 1L) dat$X_det[idx, -1L, drop = FALSE] else NULL
    Tr_in <- if (!is.null(dat$traits)) {
      if (ncol(dat$traits) > 1L && colnames(dat$traits)[1L] == "Intercept") dat$traits[, -1L, drop = FALSE] else dat$traits
    } else NULL
    d_sub <- prep_opportunistic_data(
      Y = dat$Y[idx, , drop = FALSE],
      site = v_site[idx], year = v_year[idx],
      week = if (!is.null(dat$visit_week)) dat$visit_week[idx] else NULL,
      observer = if (!is.null(dat$visit_observer)) dat$visit_observer[idx] else NULL,
      X_occ = Xo_in, X_det = Xd_in,
      traits = Tr_in, phylo = dat$phylo, coords = dat$coords,
      n_sites = dat$n_sites, n_years = dat$n_years,
      n_weeks = dat$n_weeks, n_observers = dat$n_observers
    )
    d_sub$phenology_bf <- dat$phenology_bf
    d_sub
  }

  list(train = mk_sub(idx_tr), val = mk_sub(idx_va), by = by,
       train_sites = tr_sites, val_sites = va_sites)
}

#' Frequentist Confidence Intervals, Universal Inference & Ecological Predictions
#'
#' Calibrated frequentist inference and post-estimation prediction utilities for
#' \code{"autoJSDM"} fits:
#' \itemize{
#'   \item \code{confint.autoJSDM()}: Frequentist confidence intervals for
#'     environmental slopes, detection slopes, fourth-corner trait effects
#'     (Student-\emph{t} with \eqn{S - Q} df), and linearised interannual
#'     occupancy trends computed strictly from the exact joint GH + Louis +
#'     spatial-Schur observed information and site-clustered Huber--White
#'     sandwich covariance matrices.
#'   \item \code{validate_jsdm()}: Exact finite-sample split-sample Universal
#'     Inference (Wasserman, Ramdas & Balakrishnan, 2020) refitting the
#'     composite-null MLE on independent held-out sites/visits and controlling
#'     FWER (weighted Bonferroni) or FDR (weighted e-BH).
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
#'   Huber--White sandwich with exact Louis + GH + spatial-Schur observed-info
#'   floor) or \code{"observed"} (exact marginalized observed information).
#' @param ... Additional arguments.
#' @return A tidy \code{data.frame} of estimates, standard errors, confidence
#'   bounds, z-statistics, and two-sided Wald p-values.
#' @example examples/confint.autoJSDM.R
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

  # parm == "trends": exact frequentist linearised slope SE via joint Fisher/sandwich Cov(B_time)
  if (is.null(object$temporal_trends) || is.null(object$cov_time_obs)) {
    stop("No temporal trends with Fisher covariance were fitted.")
  }
  Bt <- object$temporal_basis$B
  n_y <- nrow(Bt); S <- object$n_species
  yr <- seq_len(n_y) - mean(seq_len(n_y))
  c_lin <- yr / sum(yr^2)                       # linear trend contrast across years
  w_lin <- as.numeric(crossprod(Bt, c_lin))     # contrast on B_time basis coefficients
  slopes <- as.numeric(crossprod(w_lin, object$B_time))
  se_sl <- numeric(S)
  for (j in seq_len(S)) {
    v_obs <- max(0, as.numeric(crossprod(w_lin, object$cov_time_obs[, , j] %*% w_lin)))
    v_snd <- max(0, as.numeric(crossprod(w_lin, object$cov_time_sand[, , j] %*% w_lin)))
    se_sl[j] <- if (type == "sandwich") sqrt(max(v_obs, v_snd)) else sqrt(v_obs)
  }
  zval <- slopes / pmax(1e-12, se_sl)
  pval <- 2 * stats::pnorm(-abs(zval))
  data.frame(
    species = object$species,
    slope_per_year = slopes,
    se = se_sl,
    lower = slopes - z_crit * se_sl,
    upper = slopes + z_crit * se_sl,
    z = zval,
    p_value = pval,
    significant = pval < (1 - level),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

#' Exact Finite-Sample Split-Sample Universal Inference for autoJSDM
#'
#' Confirm fitted environmental covariates, interannual trends, seasonal
#' phenology, spatial latent factors, or observer-behaviour factors on an
#' independent validation split using composite-null Universal Inference
#' e-values (Wasserman, Ramdas & Balakrishnan, 2020) with weighted Bonferroni
#' (\code{control = "FWER"}) or weighted e-BH (\code{control = "FDR"},
#' Wang & Ramdas, 2022) multiplicity control.
#'
#' Under \code{null_mode = "refit"} (the default, required for valid composite-null
#' error control), the null MLE \eqn{\hat{\theta}_{0,\mathrm{val}}} is refitted
#' directly on \code{newdata} for every tested hypothesis \eqn{H_0}, yielding
#' exact composite-null e-values
#' \eqn{E = \mathcal{L}_{\mathrm{val}}(\hat{\theta}_1) / \mathcal{L}_{\mathrm{val}}(\hat{\theta}_{0,\mathrm{val}})}.
#' For occupancy hypotheses (\code{"env"}, \code{"temporal"},
#' \code{"spatial_factors"}, \code{"spatiotemporal_factors"}), \code{newdata}
#' must come from independent held-out sites (see \code{\link{split_opportunistic_data}}
#' with \code{by = "site"}); a warning is issued if sites overlap with training.
#'
#' @param object A frozen \code{"autoJSDM"} fit trained strictly on an
#'   independent training split.
#' @param newdata For standard JSDM: an \code{N_val x S} response matrix or a
#'   list \code{list(Y = ..., X = ..., coords = ...)}. For occupancy JSDM: an
#'   independent \code{"autoJSDM_data"} validation split (use
#'   \code{split_opportunistic_data(..., by = "site")} for occupancy tests).
#' @param tests Character vector of model blocks to test: any subset of
#'   \code{c("env", "temporal", "phenology", "spatial_factors",
#'   "observer_factors", "spatiotemporal_factors")} (defaults to fitted blocks).
#' @param alpha Target FWER or FDR level in \code{(0, 1)} (default \code{0.05}).
#' @param control Multiplicity adjustment: \code{"FWER"} (weighted Bonferroni)
#'   or \code{"FDR"} (weighted e-BH).
#' @param null_mode Null-model construction mode:
#'   \itemize{
#'     \item \code{"refit"} (default): exact finite-sample composite-null
#'       Universal Inference (Wasserman, Ramdas & Balakrishnan, 2020), refitting
#'       the composite-null MLE \eqn{\hat{\theta}_{0,\mathrm{val}}} directly on
#'       \code{newdata}. Guarantees \eqn{\mathbb{E}_{H_0}[E] \le 1} for every
#'       finite sample size, though power can be conservative when the number of
#'       nuisance parameters is large relative to the validation split size.
#'     \item \code{"train_refit"}: site-split out-of-sample predictive validation
#'       requiring \code{train_data}. Refits the reduced null model
#'       \eqn{\hat{\theta}_{0,\mathrm{train}}} strictly on \code{train_data}
#'       (putting full and null models on identical regularisation footing) and
#'       evaluates independent per-site GH-marginalized log-likelihood
#'       differences \eqn{\Delta_s = \ell_s(\hat{\theta}_1) - \ell_s(\hat{\theta}_{0,\mathrm{train}})}
#'       on held-out sites in \code{newdata} via a one-sided site-clustered
#'       paired \emph{t}-test (Bonferroni FWER / BH FDR).
#'     \item \code{"fixed"}: simple-null fixed deletion without refitting
#'       nuisances (valid only under orthogonal point nulls).
#'   }
#' @param train_data Optional \code{"autoJSDM_data"} training split (required
#'   when \code{null_mode = "train_refit"}).
#' @param max_null_iter Maximum L-BFGS iterations when refitting each reduced
#'   null model (default \code{80L}).
#' @return A \code{data.frame} with one row per tested component/block containing
#'   \code{term}, \code{log_e}, \code{e_value}, \code{p_value}, \code{adjusted},
#'   \code{threshold}, and \code{confirmed}.
#' @references Wasserman, Ramdas and Balakrishnan (2020), Universal inference,
#'   \doi{10.1073/pnas.1922664117}. Wang and Ramdas (2022), False discovery rate
#'   control with e-values, \doi{10.1111/rssb.12489}.
#' @example examples/validate_jsdm.R
#' @export
validate_jsdm <- function(object, newdata, tests = NULL, alpha = 0.05,
                          control = c("FWER", "FDR"),
                          null_mode = c("refit", "train_refit", "fixed"),
                          train_data = NULL,
                          max_null_iter = 80L) {
  stopifnot(inherits(object, "autoJSDM"))
  control <- match.arg(control)
  null_mode <- match.arg(null_mode)
  if (null_mode == "train_refit" && identical(object$mode, "occupancy") && is.null(train_data)) {
    stop("Supply 'train_data' (the training autoJSDM_data split) when null_mode = 'train_refit'.")
  }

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
      lw <- log(w) + log_e
      o <- order(lw, decreasing = TRUE)
      rk <- seq_len(m)
      need <- log(1 / (alpha * rk))
      pass <- which(lw[o] >= need)
      k_rej <- if (length(pass)) max(pass) else 0L
      conf <- rep(FALSE, m)
      if (k_rej > 0L) conf[o[seq_len(k_rej)]] <- TRUE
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

  # ---- Standard JSDM Universal Inference ----
  if (identical(object$mode, "standard")) {
    Y_val <- if (is.list(newdata)) as.matrix(newdata$Y) else as.matrix(newdata)
    X_val <- if (is.list(newdata) && !is.null(newdata$X)) .prep_design(newdata$X, nrow(Y_val), "env") else object$X
    coords_val <- if (is.list(newdata) && !is.null(newdata$coords)) newdata$coords else NULL
    obs <- is.finite(Y_val)
    W_val <- matrix(as.numeric(obs), nrow(Y_val), ncol(Y_val))
    Yc <- Y_val; Yc[!obs] <- 0.0
    fam <- object$family; phi <- object$dispersion
    S <- ncol(Y_val); Nv <- nrow(Y_val)

    eval_ll_std <- function(eta) {
      idx <- which(obs)
      yv <- Yc[idx]; ev <- pmax(-20, pmin(20, eta[idx]))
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

    U_val <- if (object$k > 0L) {
      if (!is.null(coords_val) && !is.null(object$spatial_basis) && !is.null(object$A_spatial)) {
        .eval_spatial_basis(object$spatial_basis, coords_val) %*% object$A_spatial
      } else if (nrow(Y_val) == object$n_sites && is.null(coords_val)) {
        object$U
      } else {
        matrix(0, Nv, object$k)
      }
    } else matrix(0, Nv, 0L)

    eta_lv <- if (object$k > 0L) tcrossprod(U_val, object$V) else matrix(0, Nv, S)
    eta_full <- X_val %*% object$beta + eta_lv
    ll_full <- eval_ll_std(eta_full)

    terms <- character(0); log_e <- numeric(0)
    S_zero <- matrix(0, 0L, 0L)
    if (ncol(X_val) > 1L && (is.null(tests) || "env" %in% tests)) {
      if (null_mode == "refit") {
        # Exact composite-null MLE on validation data with beta_env = 0 (free intercepts + optional spatial basis)
        X0 <- X_val[, 1L, drop = FALSE]
        B0_init <- object$beta[1L, , drop = FALSE]
        f0 <- penalised_glm_cols_cpp(Yc, W_val, eta_lv, X0, B0_init,
                                     matrix(0, 1L, S), matrix(1e-5, 1L, S),
                                     S_zero, 0.0, fam$id, fam$theta, 8L, object$ncores)
        ll_null <- eval_ll_std(X0 %*% f0$B + eta_lv)
      } else {
        ll_null <- eval_ll_std(eta_full - X_val[, -1L, drop = FALSE] %*% object$beta[-1L, , drop = FALSE])
      }
      terms <- c(terms, "env_covariates")
      log_e <- c(log_e, ll_full - ll_null)
    }
    if (object$k > 0L && (is.null(tests) || "spatial_factors" %in% tests)) {
      for (d in seq_len(object$k)) {
        eta_del_lv <- eta_lv - tcrossprod(U_val[, d, drop = FALSE], object$V[, d, drop = FALSE])
        if (null_mode == "refit") {
          f0 <- penalised_glm_cols_cpp(Yc, W_val, eta_del_lv, X_val, object$beta,
                                       matrix(0, ncol(X_val), S), matrix(1e-5, ncol(X_val), S),
                                       S_zero, 0.0, fam$id, fam$theta, 8L, object$ncores)
          ll_null <- eval_ll_std(X_val %*% f0$B + eta_del_lv)
        } else {
          ll_null <- eval_ll_std(X_val %*% object$beta + eta_del_lv)
        }
        terms <- c(terms, paste0("latent_factor_", d))
        log_e <- c(log_e, ll_full - ll_null)
      }
    }
    return(adjust_e(terms, log_e))
  }

  # ---- Occupancy JSDM Exact Composite-Null Universal Inference ----
  stopifnot(inherits(newdata, "autoJSDM_data"))
  dat_v <- newdata
  S <- object$n_species
  val_sites <- sort(unique(dat_v$unit_site))
  overlap_sites <- intersect(object$train_sites, val_sites)
  occ_tests <- c("env", "temporal", "spatial_factors", "spatiotemporal_factors")
  want <- function(nm) is.null(tests) || (nm %in% tests)
  if (length(overlap_sites) > 0L && any(vapply(occ_tests, want, logical(1)))) {
    warning(sprintf(
      "Validation data share %d/%d sites with the training fit. Because latent presences z_{u,j} and site random effects r_{s,j} are shared within a site, site-level splitting via split_opportunistic_data(..., by = 'site') is required for valid Universal Inference on occupancy hypotheses.",
      length(overlap_sites), length(val_sites)
    ), call. = FALSE)
  }

  Xo_site <- dat_v$X_occ
  Po <- ncol(Xo_site)
  Xo_u <- Xo_site[dat_v$unit_site, , drop = FALSE]
  Xd <- dat_v$X_det
  Pd <- ncol(Xd)
  sw_obj <- if (!is.null(object$sigma_w)) object$sigma_w else rep(0.0, S)
  use_re <- isTRUE(object$site_re) && any(sw_obj > 1e-8)

  # Frozen full predictor on validation set
  eo_env <- Xo_u %*% object$beta
  use_time <- !is.null(object$temporal_trends)
  Bt_yr <- if (use_time) object$temporal_basis$B else matrix(0, dat_v$n_years, 0L)
  eo_time <- if (use_time) {
    object$temporal_trends[pmin(nrow(object$temporal_trends), dat_v$unit_year), , drop = FALSE]
  } else matrix(0, dat_v$n_units, S)

  has_sp <- object$k_spatial > 0L
  B_sp_val <- if (has_sp && !is.null(object$spatial_basis) && !is.null(object$A_spatial)) {
    if (!is.null(dat_v$coords)) .eval_spatial_basis(object$spatial_basis, dat_v$coords)
    else if (nrow(object$spatial_basis$B) >= dat_v$n_sites) object$spatial_basis$B[seq_len(dat_v$n_sites), , drop = FALSE]
    else NULL
  } else NULL
  U_sp_site_val <- if (!is.null(B_sp_val)) {
    B_sp_val %*% object$A_spatial
  } else if (has_sp && max(dat_v$unit_site) <= nrow(object$U)) {
    object$U
  } else matrix(0, dat_v$n_sites, 0L)
  eo_sp <- if (ncol(U_sp_site_val) > 0L) U_sp_site_val[dat_v$unit_site, , drop = FALSE] %*% t(object$V) else matrix(0, dat_v$n_units, S)

  has_st <- !is.null(object$k_st) && object$k_st > 0L && !is.null(object$st_basis)
  B_st_v <- if (has_st) {
    B_st_sp <- if (!is.null(dat_v$coords)) .eval_spatial_basis(object$st_basis$spatial_obj, dat_v$coords)
      else object$st_basis$B_space
    Ms <- object$st_basis$Ms; Mt <- object$st_basis$Mt
    Bs_u <- B_st_sp[dat_v$unit_site, , drop = FALSE]
    Bt_u <- object$st_basis$B_time[pmin(Mt, dat_v$unit_year), , drop = FALSE]
    out_st <- matrix(0, dat_v$n_units, Ms * Mt)
    for (m in seq_len(Mt)) out_st[, ((m - 1L) * Ms + 1L):(m * Ms)] <- Bs_u * Bt_u[, m]
    out_st
  } else matrix(0, dat_v$n_units, 0L)
  eo_st <- if (has_st) (B_st_v %*% object$A_st) %*% t(object$V_st) else matrix(0, dat_v$n_units, S)

  eo_full <- eo_env + eo_time + eo_sp + eo_st

  ed_cov <- Xd %*% object$beta_det
  use_phen <- !is.null(object$phenology) && !is.null(dat_v$visit_week)
  Bp_wk <- if (use_phen) object$phenology_basis$B else matrix(0, max(1L, dat_v$n_weeks), 0L)
  ed_phen <- if (use_phen) {
    object$phenology[pmin(nrow(object$phenology), dat_v$visit_week), , drop = FALSE]
  } else matrix(0, dat_v$n_visits, S)
  has_obs <- object$k_obs > 0L && !is.null(dat_v$visit_observer) && max(dat_v$visit_observer) <= nrow(object$U_obs)
  U_obs_v <- if (has_obs) object$U_obs[dat_v$visit_observer, , drop = FALSE] else matrix(0, dat_v$n_visits, 0L)
  ed_obs <- if (has_obs) tcrossprod(U_obs_v, object$V_obs) else matrix(0, dat_v$n_visits, S)
  ed_full <- ed_cov + ed_phen + ed_obs

  eval_occ_gh <- function(eo, ed, sw = sw_obj) {
    occ_gh_eval_cpp(dat_v$any_seen, dat_v$Y, dat_v$start_v, dat_v$end_v,
                    dat_v$unit_site, dat_v$n_sites, eo, ed, sw, ncores = object$ncores)
  }
  eval_occ_ll <- function(eo, ed, sw = sw_obj) eval_occ_gh(eo, ed, sw)$total_loglik
  gh_full <- eval_occ_gh(eo_full, ed_full)
  ll_full <- gh_full$total_loglik
  site_ll_full <- gh_full$site_loglik[val_sites]

  # Helper: evaluate a refitted parameter set on validation sites (for train_refit mode)
  eval_res_on_val <- function(res0, use_t_n, use_p_n, keep_sp, keep_obs, use_st_n) {
    eo0 <- Xo_u %*% res0$B_occ
    if (use_t_n) eo0 <- eo0 + (Bt_yr %*% res0$B_time)[pmin(nrow(Bt_yr), dat_v$unit_year), , drop = FALSE]
    if (length(keep_sp) && !is.null(B_sp_val)) {
      eo0 <- eo0 + (B_sp_val %*% res0$A_sp)[dat_v$unit_site, , drop = FALSE] %*% t(res0$V_sp)
    }
    if (use_st_n) eo0 <- eo0 + (B_st_v %*% res0$A_st) %*% t(res0$V_st)
    ed0 <- Xd %*% res0$B_det
    if (use_p_n) ed0 <- ed0 + (Bp_wk %*% res0$B_phen)[pmin(nrow(Bp_wk), dat_v$visit_week), , drop = FALSE]
    if (length(keep_obs)) ed0 <- ed0 + res0$U_obs[dat_v$visit_observer, , drop = FALSE] %*% t(res0$V_obs)
    sw0 <- if (use_re) exp(pmax(-4.5, pmin(2.0, res0$log_sigma_w))) else rep(0.0, S)
    eval_occ_gh(eo0, ed0, sw0)
  }

  # Composite-null refitter via compiled C++17 OpenMP L-BFGS (on newdata for "refit" or train_data for "train_refit")
  S_zero <- matrix(0, 0L, 0L)
  refit_null_occ <- function(fix_env = FALSE, drop_time = FALSE, drop_phen = FALSE,
                             drop_sp_idx = integer(0), drop_obs_idx = integer(0),
                             drop_st = FALSE) {
    fit_dat <- if (null_mode == "train_refit") train_data else dat_v
    on_tr <- (null_mode == "train_refit")
    keep_sp <- if (has_sp && !is.null(B_sp_val)) setdiff(seq_len(object$k_spatial), drop_sp_idx) else integer(0)
    keep_obs <- if (has_obs) setdiff(seq_len(object$k_obs), drop_obs_idx) else integer(0)
    use_t_n <- use_time && !drop_time
    use_p_n <- use_phen && !drop_phen
    use_st_n <- has_st && !drop_st

    Bsp_fit <- if (length(keep_sp)) {
      if (on_tr) {
        if (!is.null(fit_dat$coords)) .eval_spatial_basis(object$spatial_basis, fit_dat$coords)
        else object$spatial_basis$B[seq_len(fit_dat$n_sites), , drop = FALSE]
      } else B_sp_val
    } else matrix(0, fit_dat$n_sites, 0L)

    Bst_fit <- if (use_st_n) {
      if (on_tr) {
        Bs_tr <- if (!is.null(fit_dat$coords)) .eval_spatial_basis(object$st_basis$spatial_obj, fit_dat$coords)
          else object$st_basis$B_space
        Ms <- object$st_basis$Ms; Mt <- object$st_basis$Mt
        Bs_u <- Bs_tr[fit_dat$unit_site, , drop = FALSE]
        Bt_u <- object$st_basis$B_time[pmin(Mt, fit_dat$unit_year), , drop = FALSE]
        out_s <- matrix(0, fit_dat$n_units, Ms * Mt)
        for (m in seq_len(Mt)) out_s[, ((m - 1L) * Ms + 1L):(m * Ms)] <- Bs_u * Bt_u[, m]
        out_s
      } else B_st_v
    } else matrix(0, fit_dat$n_units, 0L)

    Bo0 <- object$beta
    if (fix_env && Po > 1L) Bo0[-1L, ] <- 0.0
    Bt0 <- if (use_t_n) object$B_time else matrix(0, 0L, S)
    Bp0 <- if (use_p_n) object$B_phen else matrix(0, 0L, S)
    Asp0 <- if (length(keep_sp)) object$A_spatial[, keep_sp, drop = FALSE] else matrix(0, 0L, 0L)
    Vsp0 <- if (length(keep_sp)) object$V[, keep_sp, drop = FALSE] else matrix(0, S, 0L)
    Ast0 <- if (use_st_n) object$A_st else matrix(0, 0L, 0L)
    Vst0 <- if (use_st_n) object$V_st else matrix(0, S, 0L)
    Uob0 <- if (length(keep_obs)) object$U_obs[, keep_obs, drop = FALSE] else matrix(0, max(1L, fit_dat$n_observers), 0L)
    Vob0 <- if (length(keep_obs)) object$V_obs[, keep_obs, drop = FALSE] else matrix(0, S, 0L)

    pr <- object$priors
    pm_o_u <- if (on_tr && !is.null(pr$pm_occ)) pr$pm_occ else matrix(0, Po, S)
    pp_o_u <- if (on_tr && !is.null(pr$pp_occ)) pr$pp_occ else matrix(1e-4, Po, S)
    pm_d_u <- if (on_tr && !is.null(pr$pm_det)) pr$pm_det else matrix(0, Pd, S)
    pp_d_u <- if (on_tr && !is.null(pr$pp_det)) pr$pp_det else matrix(1e-4, Pd, S)
    pv_sp_u <- if (on_tr && !is.null(pr$pen_v_sp) && length(keep_sp)) pr$pen_v_sp[keep_sp] else rep(if (on_tr) 0.25 else 1e-3, max(1L, length(keep_sp)))
    pu_ob_u <- if (on_tr && !is.null(pr$pen_u_obs) && length(keep_obs)) pr$pen_u_obs[keep_obs] else rep(if (on_tr) 0.25 else 1e-3, max(1L, length(keep_obs)))
    pv_ob_u <- if (on_tr && !is.null(pr$pen_v_obs) && length(keep_obs)) pr$pen_v_obs[keep_obs] else rep(if (on_tr) 0.25 else 1e-3, max(1L, length(keep_obs)))
    lm_st_u <- if (on_tr && !is.null(pr$lam_st) && use_st_n) pr$lam_st else rep(if (on_tr) 1.0 else 0.2, max(1L, object$k_st))
    pv_st_u <- if (on_tr && !is.null(pr$pen_v_st) && use_st_n) pr$pen_v_st else rep(if (on_tr) 0.25 else 1e-3, max(1L, object$k_st))

    res0 <- occ_lbfgs_cpp(
      any_seen = fit_dat$any_seen, Y = fit_dat$Y, start_v = fit_dat$start_v, end_v = fit_dat$end_v,
      unit_site = fit_dat$unit_site, unit_year = fit_dat$unit_year,
      visit_week = if (use_p_n) fit_dat$visit_week else integer(0),
      visit_obs = if (length(keep_obs)) fit_dat$visit_observer else integer(0),
      N_sites = fit_dat$n_sites, N_years = fit_dat$n_years,
      N_weeks = max(1L, fit_dat$n_weeks), N_obs = max(1L, fit_dat$n_observers),
      X_occ_site = fit_dat$X_occ,
      B_time_yr = if (use_t_n) Bt_yr else matrix(0, fit_dat$n_years, 0L),
      X_det = fit_dat$X_det,
      B_phen_wk = if (use_p_n) Bp_wk else matrix(0, max(1L, fit_dat$n_weeks), 0L),
      B_sp_site = Bsp_fit, B_st_u = Bst_fit,
      B_occ0 = Bo0, B_time0 = Bt0, B_det0 = object$beta_det, B_phen0 = Bp0,
      log_sigma_w0 = if (use_re) log(pmax(1e-2, sw_obj)) else numeric(0),
      A_sp0 = Asp0, V_sp0 = Vsp0, A_st0 = Ast0, V_st0 = Vst0,
      U_obs0 = Uob0, V_obs0 = Vob0,
      pm_occ = pm_o_u, pp_occ = pp_o_u,
      pm_det = pm_d_u, pp_det = pp_d_u,
      S_time = if (use_t_n) object$temporal_basis$S else S_zero,
      lam_time = if (use_t_n) (if (on_tr) object$lam_time else pmin(0.5, object$lam_time)) else 1.0,
      S_phen = if (use_p_n) object$phenology_basis$S else S_zero,
      lam_phen = if (use_p_n) (if (on_tr) object$lam_phen else pmin(0.5, object$lam_phen)) else 1.0,
      phen_overall = if (use_p_n) (if (on_tr) rowMeans(object$B_phen) else rep(0, ncol(Bp_wk))) else numeric(0),
      S_sp = if (length(keep_sp)) object$spatial_basis$S else S_zero,
      lam_sp = if (length(keep_sp)) (if (on_tr) object$lam_spatial[keep_sp] else pmin(0.5, object$lam_spatial[keep_sp])) else 1.0,
      pen_v_sp = pv_sp_u,
      S_st = if (use_st_n) object$st_basis$S else S_zero,
      lam_st = lm_st_u,
      pen_v_st = pv_st_u,
      pen_u_obs = pu_ob_u,
      pen_v_obs = pv_ob_u,
      use_site_re = use_re, sw_prior_prec = if (on_tr) 0.08 else 1e-3,
      fix_env_slopes = fix_env, max_iter = as.integer(max_null_iter),
      m_hist = 12L, rel_tol = 1e-6, grad_tol = 1e-3, ncores = object$ncores
    )
    if (on_tr) {
      gh0 <- eval_res_on_val(res0, use_t_n, use_p_n, keep_sp, keep_obs, use_st_n)
      list(total = gh0$total_loglik, site_ll = gh0$site_loglik[val_sites])
    } else {
      list(total = res0$loglik, site_ll = NULL)
    }
  }

  terms <- character(0); log_e <- numeric(0); p_paired <- numeric(0); t_paired <- numeric(0)
  record_block <- function(nm, res_null) {
    terms <<- c(terms, nm)
    log_e <<- c(log_e, ll_full - res_null$total)
    if (null_mode == "train_refit") {
      d_s <- site_ll_full - res_null$site_ll
      nv_s <- length(d_s)
      sd_d <- stats::sd(d_s)
      t_v <- if (nv_s >= 2L && is.finite(sd_d) && sd_d > 1e-12) mean(d_s) / (sd_d / sqrt(nv_s)) else 0.0
      p_v <- if (nv_s >= 2L) stats::pt(t_v, df = nv_s - 1L, lower.tail = FALSE) else 1.0
      t_paired <<- c(t_paired, t_v)
      p_paired <<- c(p_paired, p_v)
    }
  }

  if (Po > 1L && want("env")) {
    r0 <- if (null_mode != "fixed") refit_null_occ(fix_env = TRUE) else
      list(total = eval_occ_ll(eo_full - Xo_u[, -1L, drop = FALSE] %*% object$beta[-1L, , drop = FALSE], ed_full))
    record_block("env_covariates", r0)
  }
  if (use_time && want("temporal")) {
    r0 <- if (null_mode != "fixed") refit_null_occ(drop_time = TRUE) else
      list(total = eval_occ_ll(eo_full - eo_time, ed_full))
    record_block("temporal_trends", r0)
  }
  if (use_phen && want("phenology")) {
    r0 <- if (null_mode != "fixed") refit_null_occ(drop_phen = TRUE) else
      list(total = eval_occ_ll(eo_full, ed_full - ed_phen))
    record_block("phenology", r0)
  }
  if (has_sp && want("spatial_factors")) {
    if (null_mode != "fixed") {
      record_block("spatial_factors", refit_null_occ(drop_sp_idx = seq_len(object$k_spatial)))
    } else {
      for (d in seq_len(object$k_spatial)) {
        eo_del <- eo_full - U_sp_site_val[dat_v$unit_site, d, drop = FALSE] %*% t(object$V[, d, drop = FALSE])
        record_block(paste0("spatial_factor_", d), list(total = eval_occ_ll(eo_del, ed_full)))
      }
    }
  }
  if (has_obs && want("observer_factors")) {
    if (null_mode != "fixed") {
      record_block("observer_factors", refit_null_occ(drop_obs_idx = seq_len(object$k_obs)))
    } else {
      for (d in seq_len(object$k_obs)) {
        ed_del <- ed_full - tcrossprod(U_obs_v[, d, drop = FALSE], object$V_obs[, d, drop = FALSE])
        record_block(paste0("observer_factor_", d), list(total = eval_occ_ll(eo_full, ed_del)))
      }
    }
  }
  if (has_st && want("spatiotemporal_factors")) {
    r0 <- if (null_mode != "fixed") refit_null_occ(drop_st = TRUE) else
      list(total = eval_occ_ll(eo_full - eo_st, ed_full))
    record_block("spatiotemporal_factors", r0)
  }

  if (null_mode == "train_refit") {
    m <- length(terms)
    adj_p <- if (m > 0L) stats::p.adjust(p_paired, method = if (control == "FWER") "bonferroni" else "BH") else numeric(0)
    return(data.frame(
      term = terms,
      log_e = as.numeric(log_e),
      t_stat = as.numeric(t_paired),
      p_value = as.numeric(p_paired),
      adjusted = as.numeric(adj_p),
      threshold = rep(alpha, m),
      confirmed = adj_p < alpha,
      stringsAsFactors = FALSE
    ))
  }

  adjust_e(terms, log_e)
}

#' Extract Residual Interspecific Association or Observer Correlation Matrix
#'
#' @param object A fitted \code{"autoJSDM"} object.
#' @param type Which latent association matrix: \code{"spatial"} (default),
#'   \code{"observer"}, or \code{"spatiotemporal"}.
#' @return An \code{S x S} correlation matrix.
#' @example examples/species_associations.R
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
#' Fast out-of-sample predictions across arbitrary new sites/waterbodies and
#' years from an \code{"autoJSDM"} fit. When persistent waterbody random effects
#' \eqn{\sigma_{w,j}} were fitted, response-scale occupancy predictions integrate
#' over \eqn{r_{s,j} \sim \mathcal{N}(0, \sigma_{w,j}^2)} via exact 9-point
#' Gauss--Hermite quadrature for new sites (or add posterior \eqn{\hat{r}_{s,j}}
#' when predicting on training sites).
#'
#' @param object A fitted \code{"autoJSDM"} object.
#' @param X_new Optional environmental covariate matrix for new sites (defaults
#'   to the fitted sites).
#' @param coords_new Optional 2-column coordinates for new sites (projects onto
#'   the fitted spatial and spatiotemporal B-spline latent fields).
#' @param years Optional integer vector of year indices to predict (defaults to
#'   all fitted years \code{1:n_years}).
#' @param type \code{"response"} (occupancy probability in \code{[0, 1]}) or
#'   \code{"link"} (logit scale).
#' @param scale For \code{predict_phenology()}: \code{"relative"} (rescaled to
#'   \code{[0, 1]} per species) or \code{"logit"}.
#' @param level Confidence level for \code{predict_trends()} (default \code{0.95}).
#' @param ci_type Variance estimator for \code{predict_trends()}:
#'   \code{"sandwich"} (default) or \code{"observed"}.
#' @return A 3-D array (\code{n_sites x n_years x S}) for
#'   \code{predict_occupancy()}, a list of richness trajectories and 15-year
#'   change slopes for \code{predict_richness()}, a matrix for
#'   \code{predict_phenology()}, and a tidy \code{data.frame} for
#'   \code{predict_trends()}.
#' @example examples/jsdm_predictions.R
#' @name jsdm_predictions
#' @export
predict_occupancy <- function(object, X_new = NULL, coords_new = NULL,
                              years = NULL, type = c("response", "link")) {
  stopifnot(inherits(object, "autoJSDM"))
  type <- match.arg(type)
  is_new <- !is.null(X_new) || !is.null(coords_new)
  Xo <- if (is.null(X_new)) object$X_occ %||% object$X else .prep_design(X_new, nrow(X_new), "env")
  ns <- nrow(Xo); S <- object$n_species
  base <- Xo %*% object$beta
  if (object$k > 0L) {
    if (!is.null(coords_new) && !is.null(object$spatial_basis) && !is.null(object$A_spatial)) {
      U_proj <- .eval_spatial_basis(object$spatial_basis, coords_new) %*% object$A_spatial
      base <- base + tcrossprod(U_proj, object$V)
    } else if (!is_new && nrow(object$U) == ns) {
      base <- base + tcrossprod(object$U, object$V)
    }
  }
  if (!is_new && isTRUE(object$site_re) && !is.null(object$r_post) && nrow(object$r_post) == ns) {
    base <- base + object$r_post
  }
  sw_marg <- if (is_new && isTRUE(object$site_re)) object$sigma_w else NULL

  if (is.null(object$temporal_trends)) {
    out <- if (type == "response") {
      if (identical(object$mode, "occupancy")) .marginal_plogis(base, sw_marg) else object$family$linkinv(base)
    } else base
    colnames(out) <- object$species
    return(out)
  }

  n_y <- nrow(object$temporal_trends)
  yrs <- if (is.null(years)) seq_len(n_y) else as.integer(years)
  has_st <- !is.null(object$k_st) && object$k_st > 0L && !is.null(object$st_basis)
  B_st_sp <- if (has_st) {
    if (!is.null(coords_new)) .eval_spatial_basis(object$st_basis$spatial_obj, coords_new)
    else if (!is_new && nrow(object$st_basis$B_space) == ns) object$st_basis$B_space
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
    arr[, ii, ] <- if (type == "response") .marginal_plogis(eta_t, sw_marg) else eta_t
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
  apply(ph, 2L, function(v) {
    p <- stats::plogis(v)
    rng <- range(p)
    if (diff(rng) > 1e-12) (p - rng[1L]) / diff(rng) else rep(0.5, length(p))
  })
}

#' @rdname jsdm_predictions
#' @export
predict_trends <- function(object, X_new = NULL, coords_new = NULL,
                           level = 0.95, ci_type = c("sandwich", "observed")) {
  ci_type <- match.arg(ci_type)
  psi <- predict_occupancy(object, X_new = X_new, coords_new = coords_new, type = "response")
  if (length(dim(psi)) != 3L) stop("No multi-year temporal trends were fitted.")
  n_y <- dim(psi)[2L]; S <- dim(psi)[3L]
  z_c <- stats::qnorm(0.5 + level / 2)
  Bt <- object$temporal_basis$B

  rows <- vector("list", S)
  for (j in seq_len(S)) {
    m_yr <- colMeans(psi[, , j, drop = FALSE])
    d_yr <- colMeans(psi[, , j, drop = FALSE] * (1 - psi[, , j, drop = FALSE]))
    # Exact joint delta-method SE for (Intercept + b_t^T B_time) from cov_it_obs / cov_it_sand!
    se_eta <- numeric(n_y)
    for (t in seq_len(n_y)) {
      vt <- c(1.0, Bt[t, ])
      v_obs <- max(0, as.numeric(crossprod(vt, object$cov_it_obs[, , j] %*% vt)))
      v_snd <- max(0, as.numeric(crossprod(vt, object$cov_it_sand[, , j] %*% vt)))
      se_eta[t] <- if (ci_type == "sandwich") sqrt(max(v_obs, v_snd)) else sqrt(v_obs)
    }
    se_yr <- d_yr * se_eta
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
