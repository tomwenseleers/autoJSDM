# =============================================================================
# ecosystem.R — Standard stats S3 Methods + emmeans, marginaleffects, DHARMa,
#               and broom Interoperability for autoJSDM
# =============================================================================

#' @importFrom stats coef confint fitted formula logLik model.frame nobs
#'   predict simulate terms vcov
NULL

.onLoad <- function(libname, pkgname) {
  options(marginaleffects_model_classes = unique(c(
    getOption("marginaleffects_model_classes"), "autoJSDM"
  )))
}

.jsdm_resolve_species <- function(object, species = 1L) {
  if (is.character(species)) {
    idx <- match(species[1L], object$species)
    if (is.na(idx)) stop("Unknown species '", species[1L], "'.", call. = FALSE)
    return(idx)
  }
  as.integer(species[1L])
}

.jsdm_clean_names <- function(nms) {
  ifelse(nms == "Intercept", "(Intercept)", nms)
}

.jsdm_family_obj <- function(object) {
  fn <- if (is.list(object$family) && !is.null(object$family$name)) tolower(object$family$name) else "binomial"
  switch(fn,
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson  = stats::poisson(),
    nb       = stats::poisson("log"),
    gamma    = stats::Gamma("log"),
    stats::binomial()
  )
}

#' Standard Extractor Methods for autoJSDM (vcov, logLik, nobs, simulate)
#'
#' @param object,x,formula A fitted \code{"autoJSDM"} object.
#' @param species Integer index or species name (default \code{1L}).
#' @param component \code{"occupancy"} (default) or \code{"detection"} (for
#'   occupancy JSDMs).
#' @param type \code{"sandwich"} (default, site-clustered Huber--White) or
#'   \code{"observed"} (joint GH + Louis + spatial-Schur observed Fisher).
#' @param nsim Number of simulated response vectors for \code{simulate()}.
#' @param seed Optional RNG seed for \code{simulate()}.
#' @param ... Further arguments.
#' @example examples/autoJSDM_extractors.R
#' @name autoJSDM_extractors
#' @export
vcov.autoJSDM <- function(object, species = 1L,
                          component = c("occupancy", "detection"),
                          type = c("sandwich", "observed"), ...) {
  component <- match.arg(component)
  type <- match.arg(type)
  s <- .jsdm_resolve_species(object, species)

  if (component == "occupancy") {
    nm <- .jsdm_clean_names(rownames(object$beta))
    if (!is.null(object$cov_sand) && !is.null(object$cov_obs)) {
      V <- if (type == "sandwich") object$cov_sand[, , s] else object$cov_obs[, , s]
      V <- as.matrix(V)
      dimnames(V) <- list(nm, nm)
      return(V)
    }
    se_v <- if (type == "sandwich") object$se_sand[, s] else object$se_obs[, s]
    X_env <- if (!is.null(object$X_occ)) object$X_occ else object$X
    if (!is.null(X_env)) {
      C_x <- tryCatch(stats::cov2cor(solve(crossprod(X_env) + diag(1e-8, ncol(X_env)))),
                      error = function(e) diag(1.0, length(se_v)))
      V <- outer(se_v, se_v) * C_x
    } else {
      V <- diag(se_v^2, length(se_v))
    }
    dimnames(V) <- list(nm, nm)
    return(V)
  }

  # Detection component (occupancy mode)
  if (is.null(object$beta_det)) stop("Detection component exists only for site-occupancy JSDMs.", call. = FALSE)
  nm <- .jsdm_clean_names(rownames(object$beta_det))
  se_v <- if (type == "sandwich") object$se_sand_det[, s] else object$se_obs_det[, s]
  V <- diag(se_v^2, length(se_v))
  dimnames(V) <- list(nm, nm)
  V
}

#' @rdname autoJSDM_extractors
#' @export
nobs.autoJSDM <- function(object, ...) {
  as.integer(if (identical(object$mode, "occupancy")) object$n_visits else object$n_sites)
}

#' @rdname autoJSDM_extractors
#' @export
logLik.autoJSDM <- function(object, ...) {
  df_v <- length(object$beta) + (if (!is.null(object$beta_det)) length(object$beta_det) else 0L)
  structure(as.numeric(object$loglik), nobs = nobs.autoJSDM(object),
            df = as.integer(df_v), class = "logLik")
}

#' @rdname autoJSDM_extractors
#' @export
formula.autoJSDM <- function(x, ...) {
  nm <- .jsdm_clean_names(rownames(x$beta))
  covs <- setdiff(nm, "(Intercept)")
  rhs <- if (length(covs)) paste(covs, collapse = " + ") else "1"
  stats::as.formula(paste0(".autoJSDM_y ~ ", rhs))
}

#' @rdname autoJSDM_extractors
#' @export
terms.autoJSDM <- function(x, ...) stats::delete.response(stats::terms(formula.autoJSDM(x)))

#' @rdname autoJSDM_extractors
#' @export
model.frame.autoJSDM <- function(formula, ...) {
  X_env <- if (!is.null(formula$X_occ)) formula$X_occ else formula$X
  if (is.null(X_env)) stop("Environmental covariate matrix X / X_occ not stored.", call. = FALSE)
  nm <- .jsdm_clean_names(colnames(X_env))
  keep <- which(nm != "(Intercept)")
  if (!length(keep)) return(data.frame(row.names = seq_len(nrow(X_env))))
  df <- as.data.frame(X_env[, keep, drop = FALSE])
  colnames(df) <- nm[keep]
  df
}

#' @rdname autoJSDM_extractors
#' @export
simulate.autoJSDM <- function(object, nsim = 1, seed = NULL, species = 1L, ...) {
  if (!is.null(seed)) set.seed(seed)
  s <- .jsdm_resolve_species(object, species)
  mu <- if (identical(object$mode, "occupancy")) as.numeric(object$psi[, s]) else as.numeric(object$mu[, s])
  n <- length(mu)
  fn <- if (is.list(object$family) && !is.null(object$family$name)) tolower(object$family$name) else "binomial"
  draw_one <- function() {
    if (fn == "binomial") stats::rbinom(n, 1L, pmin(1 - 1e-12, pmax(1e-12, mu)))
    else if (fn == "poisson") stats::rpois(n, pmax(1e-12, mu))
    else if (fn == "nb") stats::rnbinom(n, mu = pmax(1e-12, mu), size = object$family$theta)
    else if (fn == "gaussian") stats::rnorm(n, mu, sqrt(max(1e-8, if (!is.null(object$phi)) object$phi[s] else 1)))
    else if (fn == "gamma") { sh <- max(0.5, 1 / max(1e-4, if (!is.null(object$phi)) object$phi[s] else 0.5)); stats::rgamma(n, sh, scale = pmax(1e-12, mu) / sh) }
    else stats::rbinom(n, 1L, pmin(1 - 1e-12, pmax(1e-12, mu)))
  }
  out <- as.data.frame(replicate(as.integer(nsim), draw_one(), simplify = FALSE))
  names(out) <- paste0("sim_", seq_len(as.integer(nsim)))
  out
}

#' @rawNamespace S3method(emmeans::recover_data, autoJSDM)
recover_data.autoJSDM <- function(object, data = NULL, ...) {
  if (is.null(data)) data <- model.frame.autoJSDM(object)
  trms <- terms.autoJSDM(object)
  fcall <- call("jsdm", formula = formula.autoJSDM(object))
  emmeans::recover_data(fcall, trms, na.action = NULL, data = data, ...)
}

#' @rawNamespace S3method(emmeans::emm_basis, autoJSDM)
emm_basis.autoJSDM <- function(object, trms, xlev, grid,
                               species = 1L, vcov. = NULL, ...) {
  s <- .jsdm_resolve_species(object, species)
  mf <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
  X <- stats::model.matrix(trms, mf)
  bhat <- stats::setNames(as.numeric(object$beta[, s]), .jsdm_clean_names(rownames(object$beta)))
  V <- if (is.null(vcov.)) vcov.autoJSDM(object, species = s, component = "occupancy", type = "sandwich")
       else if (is.function(vcov.)) vcov.(object) else as.matrix(vcov.)
  nbasis <- matrix(NA_real_, 1L, 1L)
  misc <- emmeans::.std.link.labels(.jsdm_family_obj(object), list())
  list(X = X, bhat = bhat, nbasis = nbasis, V = V,
       dffun = function(k, dfargs) Inf, dfargs = list(), misc = misc)
}

#' @rawNamespace S3method(marginaleffects::get_coef, autoJSDM)
get_coef.autoJSDM <- function(model, species = 1L, ...) {
  s <- .jsdm_resolve_species(model, species)
  stats::setNames(as.numeric(model$beta[, s]), .jsdm_clean_names(rownames(model$beta)))
}

#' @rawNamespace S3method(marginaleffects::set_coef, autoJSDM)
set_coef.autoJSDM <- function(model, coefs, species = 1L, ...) {
  out <- model
  s <- .jsdm_resolve_species(out, species)
  clean_r <- .jsdm_clean_names(rownames(out$beta))
  cm <- intersect(clean_r, names(coefs))
  if (length(cm)) out$beta[match(cm, clean_r), s] <- coefs[cm]
  out
}

#' @rawNamespace S3method(marginaleffects::get_vcov, autoJSDM)
get_vcov.autoJSDM <- function(model, vcov = NULL, species = 1L, ...) {
  if (is.character(vcov) && vcov %in% c("sandwich", "observed")) {
    return(vcov.autoJSDM(model, species = species, component = "occupancy", type = vcov))
  }
  if (is.matrix(vcov)) return(vcov)
  vcov.autoJSDM(model, species = species, component = "occupancy", type = "sandwich")
}

#' @rawNamespace S3method(marginaleffects::get_predict, autoJSDM)
get_predict.autoJSDM <- function(model, newdata, type = "response", species = 1L, ...) {
  if (is.null(type) || identical(type, "invlink(link)")) type <- "response"
  s <- .jsdm_resolve_species(model, species)
  b <- stats::setNames(as.numeric(model$beta[, s]), .jsdm_clean_names(rownames(model$beta)))
  covs <- setdiff(names(b), "(Intercept)")
  Xm <- if (length(covs)) cbind(`(Intercept)` = 1.0, as.matrix(newdata[, covs, drop = FALSE])) else matrix(1.0, nrow(newdata), 1L)
  eta <- as.numeric(Xm %*% b)
  if (type == "link") {
    est <- eta
  } else if (identical(model$mode, "occupancy") && isTRUE(model$site_re) && length(model$sigma_w) >= s) {
    est <- as.numeric(.marginal_plogis(matrix(eta, ncol = 1L), model$sigma_w[s]))
  } else {
    est <- .jsdm_family_obj(model)$linkinv(eta)
  }
  data.frame(rowid = seq_len(nrow(newdata)), estimate = as.numeric(est), stringsAsFactors = FALSE)
}

#' @rawNamespace S3method(insight::get_data, autoJSDM)
get_data.autoJSDM <- function(x, ...) {
  tryCatch(model.frame.autoJSDM(x), error = function(e) NULL)
}

.jsdm_effects_sources <- function(mod, species = 1L, vcov_type = "sandwich") {
  s <- .jsdm_resolve_species(mod, species)
  fn <- if (is.list(mod$family) && !is.null(mod$family$name)) tolower(mod$family$name) else "binomial"
  fam_eff <- switch(fn,
    gaussian = stats::gaussian(),
    binomial = stats::binomial(),
    poisson = stats::poisson(),
    nb = stats::quasipoisson("log"),
    gamma = stats::Gamma("log"),
    stats::binomial()
  )
  f_eff <- formula.autoJSDM(mod)
  df_eff <- as.data.frame(model.frame.autoJSDM(mod))
  df_eff$.autoJSDM_y <- if (fam_eff$family == "binomial") rep(c(0, 1), length.out = nrow(df_eff)) else if (fam_eff$family == "quasibinomial") rep(0.5, nrow(df_eff)) else rep(1.0, nrow(df_eff))
  cl <- call("glm", formula = f_eff, data = df_eff, family = fam_eff)
  bhat <- stats::setNames(as.numeric(mod$beta[, s]), .jsdm_clean_names(rownames(mod$beta)))
  list(
    formula = f_eff,
    call = cl,
    family = fam_eff,
    coefficients = bhat,
    vcov = as.matrix(vcov.autoJSDM(mod, species = s, component = "occupancy", type = vcov_type))
  )
}

#' @rawNamespace S3method(effects::effSources, autoJSDM)
effSources.autoJSDM <- function(mod) {
  .jsdm_effects_sources(mod, species = 1L)
}

#' @rawNamespace S3method(effects::Effect, autoJSDM)
Effect.autoJSDM <- function(focal.predictors, mod, species = 1L, vcov_type = "sandwich", ...) {
  src <- .jsdm_effects_sources(mod, species = species, vcov_type = vcov_type)
  effects::Effect.default(focal.predictors, mod, ..., sources = src)
}

#' @rawNamespace S3method(generics::tidy, autoJSDM)
tidy.autoJSDM <- function(x, conf.int = FALSE, conf.level = 0.95, se_type = "sandwich", ...) {
  ci <- confint.autoJSDM(x, parm = "occupancy", level = conf.level, se_type = se_type)
  out <- data.frame(species = ci$species, term = ci$predictor, estimate = ci$estimate,
                    std.error = ci$se, stringsAsFactors = FALSE)
  if (isTRUE(conf.int)) { out$conf.low <- ci$lower; out$conf.high <- ci$upper }
  out
}

#' @rawNamespace S3method(generics::glance, autoJSDM)
glance.autoJSDM <- function(x, ...) {
  ll <- logLik.autoJSDM(x)
  data.frame(nobs = nobs.autoJSDM(x), species = x$n_species, mode = x$mode,
             logLik = as.numeric(ll), stringsAsFactors = FALSE)
}
