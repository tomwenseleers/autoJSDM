#' Basis Functions, Smoothness Penalties, and Trait-Phylogeny Helpers
#'
#' Construct cyclic phenology splines, smooth temporal bases, 2-D B-spline
#' projected spatial bases, 3-D spatiotemporal tensor-product bases, and
#' phylogenetic correlation matrices for \code{\link{jsdm}} and
#' \code{\link{occ_jsdm}}.
#'
#' @param x Numeric vector of seasonal coordinates (e.g., week \code{1:53} or
#'   day-of-year \code{1:366}).
#' @param n_knots Number of basis functions / cyclic knots (default \code{10L}).
#' @param range_x Optional length-2 numeric range \code{c(min, max)} for cyclic
#'   wrapping (defaults to \code{range(x)}).
#' @param coords Numeric matrix (\code{N_sites x 2}) of spatial coordinates.
#' @param n_knots_1d Number of 1-D B-spline basis functions per spatial axis
#'   (default \code{8L}).
#' @param years Numeric or integer vector of unique years (or indices \code{1:T}).
#' @param n_knots_time Number of temporal B-spline basis functions.
#' @param phylo An \code{ape::phylo} object, a symmetric correlation matrix
#'   (\code{S x S}), or \code{NULL} (identity matrix).
#' @param species Optional character vector of species names for alignment.
#' @return A list containing basis matrix \code{B}, smoothness penalty matrix
#'   \code{S}, and metadata (or an \code{S x S} correlation matrix for
#'   \code{phylo_cor_matrix()}).
#' @example examples/jsdm_bases.R
#' @name jsdm_bases
#' @export
make_cyclic_basis <- function(x, n_knots = 10L, range_x = NULL) {
  x <- as.numeric(x)
  n_knots <- max(4L, as.integer(n_knots))
  if (is.null(range_x)) range_x <- range(x, na.rm = TRUE)
  knots <- seq(range_x[1L], range_x[2L], length.out = n_knots + 1L)
  B <- mgcv::cSplineDes(x, knots)
  K <- ncol(B)
  # Cyclic second-difference smoothness penalty S = D2_cyc^T D2_cyc + small ridge
  D2 <- matrix(0, K, K)
  for (i in seq_len(K)) {
    im1 <- if (i == 1L) K else i - 1L
    ip1 <- if (i == K) 1L else i + 1L
    D2[i, im1] <- 1
    D2[i, i] <- -2
    D2[i, ip1] <- 1
  }
  S <- crossprod(D2) + diag(1e-2, K)
  list(B = B, S = S, knots = knots, range_x = range_x, type = "cyclic")
}

#' @rdname jsdm_bases
#' @export
make_temporal_basis <- function(years, n_knots_time = NULL) {
  y_num <- as.numeric(years)
  n_y <- length(y_num)
  if (n_y <= 2L) {
    B <- matrix(y_num - mean(y_num), n_y, 1L)
    S <- matrix(1.0, 1L, 1L)
    return(list(B = B, S = S, years = y_num, type = "linear"))
  }
  if (is.null(n_knots_time)) n_knots_time <- min(n_y, max(4L, as.integer(round(n_y / 2)) + 2L))
  n_knots_time <- as.integer(min(n_y, max(3L, n_knots_time)))
  # Use natural/cubic B-splines or identity basis for short year series with 2nd-diff GP-like penalty
  if (n_knots_time >= n_y) {
    B <- diag(1.0, n_y)
    # Remove constant intercept direction so trend is centred (sum = 0)
    B <- sweep(B, 2L, colMeans(B), "-")
    D2 <- diff(diag(n_y), differences = 2L)
    S <- crossprod(D2) + diag(0.05, n_y)
  } else {
    rng <- range(y_num)
    inner_k <- seq(rng[1L], rng[2L], length.out = max(2L, n_knots_time - 2L))
    B <- splines::bs(y_num, knots = inner_k[-c(1L, length(inner_k))],
                     Boundary.knots = rng, intercept = TRUE)
    B <- matrix(as.numeric(B), nrow = n_y)
    K <- ncol(B)
    D2 <- if (K >= 3L) diff(diag(K), differences = 2L) else diff(diag(K), differences = 1L)
    S <- crossprod(D2) + diag(0.05, K)
  }
  list(B = B, S = S, years = y_num, type = "temporal")
}

#' @rdname jsdm_bases
#' @export
make_spatial_basis <- function(coords, n_knots_1d = 8L) {
  coords <- as.matrix(coords)
  stopifnot(ncol(coords) == 2L, nrow(coords) >= 4L)
  n_knots_1d <- max(4L, as.integer(n_knots_1d))
  # Scale coordinates preserving aspect ratio into [-1, 1]^2 (as in Fajgenblat et al. 2025)
  x0 <- coords[, 1L] - min(coords[, 1L])
  y0 <- coords[, 2L] - min(coords[, 2L])
  span <- max(c(x0, y0), 1e-12)
  xs <- 2 * (x0 / span); xs <- xs - max(xs) / 2
  ys <- 2 * (y0 / span); ys <- ys - max(ys) / 2
  scale_info <- list(min_x = min(coords[, 1L]), min_y = min(coords[, 2L]),
                     span = span, mid_x = max(2 * x0 / span) / 2,
                     mid_y = max(2 * y0 / span) / 2)

  k_seq <- seq(-1, 1, length.out = max(2L, n_knots_1d - 2L))
  inner <- if (length(k_seq) > 2L) k_seq[-c(1L, length(k_seq))] else numeric(0)
  Bx <- splines::bs(xs, knots = inner, Boundary.knots = c(-1.001, 1.001), intercept = TRUE)
  By <- splines::bs(ys, knots = inner, Boundary.knots = c(-1.001, 1.001), intercept = TRUE)
  kx <- ncol(Bx); ky <- ncol(By)
  grid <- expand.grid(ix = seq_len(kx), iy = seq_len(ky))
  B_full <- Bx[, grid$ix, drop = FALSE] * By[, grid$iy, drop = FALSE]
  active <- which(colSums(B_full) > 1e-6)
  B <- B_full[, active, drop = FALSE]
  grid_act <- grid[active, , drop = FALSE]
  M <- ncol(B)

  # 2-D discrete Laplacian smoothness penalty over active tensor-product knots (projected GP prior!)
  D1x <- diff(diag(kx), differences = 1L)
  D1y <- diff(diag(ky), differences = 1L)
  Sx_full <- kronecker(diag(ky), crossprod(D1x)) + kronecker(crossprod(D1y), diag(kx))
  S <- Sx_full[active, active, drop = FALSE] + diag(0.05, M)

  list(B = B, S = S, knots_inner = inner, active = active,
       kx = kx, ky = ky, grid = grid_act, scale_info = scale_info,
       type = "spatial")
}

# Project new spatial coordinates onto an existing spatial basis object
.eval_spatial_basis <- function(basis_obj, new_coords) {
  new_coords <- as.matrix(new_coords)
  si <- basis_obj$scale_info
  xs <- pmax(-1, pmin(1, 2 * ((new_coords[, 1L] - si$min_x) / si$span) - si$mid_x))
  ys <- pmax(-1, pmin(1, 2 * ((new_coords[, 2L] - si$min_y) / si$span) - si$mid_y))
  Bx <- splines::bs(xs, knots = basis_obj$knots_inner, Boundary.knots = c(-1.001, 1.001), intercept = TRUE)
  By <- splines::bs(ys, knots = basis_obj$knots_inner, Boundary.knots = c(-1.001, 1.001), intercept = TRUE)
  grid <- basis_obj$grid
  Bx[, grid$ix, drop = FALSE] * By[, grid$iy, drop = FALSE]
}

#' @rdname jsdm_bases
#' @export
make_spatiotemporal_basis <- function(coords, years, n_knots_1d = 4L, n_knots_time = 4L) {
  sb <- make_spatial_basis(coords, n_knots_1d = max(4L, as.integer(n_knots_1d)))
  y_u <- sort(unique(as.numeric(years)))
  n_y <- length(y_u)
  kt <- max(3L, min(n_y, as.integer(n_knots_time)))
  rng <- range(y_u)
  k_t <- seq(rng[1L], rng[2L], length.out = max(2L, kt - 2L))
  inner_t <- if (length(k_t) > 2L) k_t[-c(1L, length(k_t))] else numeric(0)
  Bt <- splines::bs(y_u, knots = inner_t, Boundary.knots = c(rng[1L] - 1e-3, rng[2L] + 1e-3), intercept = TRUE)
  Bt <- matrix(as.numeric(Bt), nrow = n_y)
  Ms <- ncol(sb$B); Mt <- ncol(Bt)
  # Separable 3-D smoothness penalty: S_space (x) I_t + I_space (x) S_time
  D1t <- if (Mt >= 2L) diff(diag(Mt), differences = 1L) else matrix(0, 1L, 1L)
  St_pen <- crossprod(D1t) + diag(0.05, Mt)
  S_full <- kronecker(diag(Mt), sb$S) + kronecker(St_pen, diag(Ms))
  list(B_space = sb$B, B_time = Bt, S = S_full, spatial_obj = sb,
       years = y_u, knots_time = inner_t, Ms = Ms, Mt = Mt, type = "spatiotemporal")
}

# Build unit-level (N_units x (Ms*Mt)) spatiotemporal basis from site & year indices
.eval_st_units <- function(st_obj, site_idx, year_idx) {
  Bs <- st_obj$B_space[site_idx, , drop = FALSE]
  Bt <- st_obj$B_time[year_idx, , drop = FALSE]
  Ms <- ncol(Bs); Mt <- ncol(Bt)
  out <- matrix(0, length(site_idx), Ms * Mt)
  for (t in seq_len(Mt)) {
    cols <- ((t - 1L) * Ms + 1L):(t * Ms)
    out[, cols] <- Bs * Bt[, t]
  }
  out
}

#' @rdname jsdm_bases
#' @export
phylo_cor_matrix <- function(phylo, species = NULL) {
  if (is.null(phylo)) {
    if (is.null(species)) stop("Provide species names when phylo is NULL.")
    S <- length(species)
    C <- diag(1.0, S)
    dimnames(C) <- list(species, species)
    return(C)
  }
  if (inherits(phylo, "phylo")) {
    if (!requireNamespace("ape", quietly = TRUE)) {
      stop("Package 'ape' is required to compute a correlation matrix from a 'phylo' tree.")
    }
    C <- ape::vcv(phylo, corr = TRUE)
  } else if (is.matrix(phylo)) {
    C <- as.matrix(phylo)
    storage.mode(C) <- "double"
    C <- 0.5 * (C + t(C))
    d <- sqrt(pmax(1e-12, diag(C)))
    C <- C / outer(d, d)
    diag(C) <- 1.0
  } else {
    stop("phylo must be an 'ape::phylo' object, a correlation matrix, or NULL.")
  }
  if (!is.null(species) && !is.null(rownames(C))) {
    if (!all(species %in% rownames(C))) {
      stop("Not all species names found in phylo correlation matrix.")
    }
    C <- C[species, species, drop = FALSE]
  }
  # Ensure strict SPD via tiny eigenvalue floor
  ev <- eigen(C, symmetric = TRUE)
  if (min(ev$values) < 1e-6) {
    vals <- pmax(ev$values, 1e-6)
    C <- ev$vectors %*% (vals * t(ev$vectors))
    C <- 0.5 * (C + t(C))
    d <- sqrt(diag(C))
    C <- C / outer(d, d)
    diag(C) <- 1.0
  }
  C
}

# Exact Empirical-Bayes / REML phylogenetic meta-regression update for species
# slopes B (P x S) given trait matrix Tr (Q x S), phylogenetic correlation
# C (S x S), and data-only exact marginalized slope variances B_var (P x S):
#   b_p ~ N_S(Tr^T g_p, sigma_p^2 * C_rho + diag(v_p)),
#   C_rho = rho * C + (1 - rho) * I_S.
# Down-weights poorly estimated species automatically via exact marginal
# covariance V_p = sigma_p^2 * C_rho + diag(B_var[p, ]), avoiding complete-data
# over-precision and shrinkage feedback loops.
.update_trait_phylo_eb <- function(B, B_var, Tr = NULL, C = NULL,
                                   estimate_phylo = TRUE, min_sd = 0.20, max_sd = 5.0,
                                   prior_mean_used = NULL, prior_prec_used = NULL) {
  P <- nrow(B); S <- ncol(B)
  if (is.null(Tr)) {
    Tr <- matrix(1.0, 1L, S)
    rownames(Tr) <- "Intercept"
  } else {
    Tr <- as.matrix(Tr)
    if (ncol(Tr) != S && nrow(Tr) == S) Tr <- t(Tr)
    stopifnot(ncol(Tr) == S)
  }
  Q <- nrow(Tr)
  Tmat <- t(Tr) # S x Q
  has_phylo <- !is.null(C) && isTRUE(estimate_phylo) && S >= 4L
  B_var <- matrix(pmax(1e-6, pmin(100.0, as.numeric(B_var))), nrow = P, ncol = S)
  # PQL / Breslow-Clayton working unshrunk species response:
  # recovers data-level estimate b_work = b_map + v_data * tau_used * (b_map - mu_used)
  # so iterated REML NEVER double-counts shrinkage or collapses sigma_p^2 -> 0!
  B_work <- B
  if (!is.null(prior_mean_used) && !is.null(prior_prec_used)) {
    shift <- B_var * prior_prec_used * (B - prior_mean_used)
    shift <- matrix(pmax(-4.0, pmin(4.0, as.numeric(shift))), nrow = P, ncol = S)
    B_work <- B + shift
  }
  pen_T <- diag(1e-5, Q); pen_T[1L, 1L] <- 1e-7

  # Exact 1-D REML for a single covariate p given fixed correlation matrix Cr
  fit_one_p <- function(bp, vp, Cr) {
    reml_s2 <- function(log_s2) {
      s2 <- exp(log_s2)
      Vp <- s2 * Cr
      diag(Vp) <- diag(Vp) + vp
      L <- tryCatch(chol(Vp), error = function(e) chol(Vp + diag(1e-5, S)))
      logdet_V <- 2 * sum(log(diag(L)))
      Vinv <- chol2inv(L)
      TVi <- Tr %*% Vinv
      TVT <- TVi %*% Tmat + pen_T
      Lt <- tryCatch(chol(TVT), error = function(e) chol(TVT + diag(1e-4, Q)))
      logdet_TVT <- 2 * sum(log(diag(Lt)))
      TVT_inv <- chol2inv(Lt)
      gp <- as.numeric(TVT_inv %*% (TVi %*% bp))
      rp <- bp - as.numeric(Tmat %*% gp)
      qf <- as.numeric(crossprod(rp, Vinv %*% rp))
      ll <- -0.5 * (logdet_V + logdet_TVT + qf)
      list(ll = ll, gp = gp, TVT_inv = TVT_inv, s2 = s2)
    }
    opt <- stats::optimize(function(ls2) reml_s2(ls2)$ll,
                           interval = c(log(min_sd^2), log(max_sd^2)),
                           maximum = TRUE, tol = 1e-3)
    reml_s2(opt$maximum)
  }

  eval_rho <- function(rho) {
    Cr <- if (has_phylo) rho * C + (1 - rho) * diag(S) else diag(S)
    G <- matrix(0, P, Q)
    G_se <- matrix(0, P, Q)
    var_mu <- matrix(0, P, S)
    sigma2 <- numeric(P)
    total_reml <- 0
    for (p in seq_len(P)) {
      fp <- fit_one_p(B_work[p, ], B_var[p, ], Cr)
      G[p, ] <- fp$gp
      G_se[p, ] <- sqrt(pmax(1e-12, diag(fp$TVT_inv)))
      var_mu[p, ] <- pmax(0, rowSums((Tmat %*% fp$TVT_inv) * Tmat))
      sigma2[p] <- fp$s2
      total_reml <- total_reml + fp$ll
    }
    list(reml_ll = total_reml, G = G, G_se = G_se, var_mu = var_mu,
         sigma2 = sigma2, Cr = Cr, rho = rho)
  }

  if (has_phylo) {
    # Coarse grid + Brent polish avoids local optima on profile REML over rho
    grid_r <- c(0, 0.15, 0.35, 0.6, 0.85)
    vals <- vapply(grid_r, function(r) eval_rho(r)$reml_ll, numeric(1))
    i_best <- which.max(vals)
    lo <- if (i_best == 1L) 0 else grid_r[i_best - 1L]
    hi <- if (i_best == length(grid_r)) 0.98 else grid_r[i_best + 1L]
    opt_r <- stats::optimize(function(r) eval_rho(r)$reml_ll,
                             interval = c(lo, hi), maximum = TRUE, tol = 0.02)
    best <- if (opt_r$objective >= vals[i_best]) eval_rho(opt_r$maximum) else eval_rho(grid_r[i_best])
  } else {
    best <- eval_rho(0)
  }

  dimnames(best$G) <- list(rownames(B), rownames(Tr))
  dimnames(best$G_se) <- dimnames(best$G)

  L_c <- tryCatch(chol(best$Cr), error = function(e) chol(best$Cr + diag(1e-4, S)))
  Cinv <- chol2inv(L_c)
  GT <- best$G %*% Tr
  R <- B_work - GT
  cinv_d <- diag(Cinv)
  prior_mean <- GT
  if (has_phylo && best$rho > 1e-4) {
    W_off <- Cinv
    diag(W_off) <- 0
    prior_mean <- GT - sweep(R %*% W_off, 2L, cinv_d, "/")
  }
  # True between-species conditional prior precision (NEVER inflated by complete-data variance!)
  prior_prec <- outer(1.0 / best$sigma2, cinv_d)
  # Keep intercept weakly regularised to avoid shrinking prevalence across species
  prior_prec[1L, ] <- pmin(prior_prec[1L, ], 0.25)

  # Kass-Steffey (1989) hyperparameter variance correction for estimating G:
  # Var_EB(beta_{p,j} | Y) = Var(beta | Y, G_hat) + w_shrink^2 * Var(T_j^T G_hat_p)
  prior_var_cond <- 1.0 / pmax(1e-8, prior_prec)
  w_shrink <- B_var / (B_var + prior_var_cond)
  ks_var <- (w_shrink^2) * best$var_mu

  list(G = best$G, G_se = best$G_se, sigma2 = best$sigma2, rho = best$rho,
       prior_mean = prior_mean, prior_prec = prior_prec, ks_var = ks_var, Cinv = Cinv)
}
