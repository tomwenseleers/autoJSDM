# =============================================================================
# autoJSDM v0.2.0 Benchmark 01: Adversarial Frequentist Coverage Stress Tests
# (Latent Factors + Spatial Confounding + Waterbody REs + Odonata-Level Low
#  Detection + Exact Fisher Trend SEs), Bias Removal, Rank Recovery, and
# 100-Replicate Site-Split Composite-Null Universal Inference
# =============================================================================
suppressPackageStartupMessages({
  library(autoJSDM)
  library(ggplot2)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoJSDM/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ncores <- 4L
n_reps <- 20L
n_ui_null <- 100L

cat(sprintf("=== Benchmark 01 (v0.2.0): %d MC coverage reps + %d null UI reps (%d threads) ===\n",
            n_reps, n_ui_null, ncores))
flush.console()

# Helper: exact linearised true trend slope & broken v0.1.0 curvature-residual heuristic
get_true_trend_slope <- function(trends_mat) {
  n_y <- nrow(trends_mat)
  yr <- seq_len(n_y) - mean(seq_len(n_y))
  c_lin <- yr / sum(yr^2)
  as.numeric(crossprod(c_lin, trends_mat))
}
v010_trend_cov <- function(fit_trends, true_sl) {
  n_y <- nrow(fit_trends); S <- ncol(fit_trends)
  yr <- seq_len(n_y) - mean(seq_len(n_y))
  cov_v <- logical(S)
  for (j in seq_len(S)) {
    y <- fit_trends[, j]
    sl <- sum(yr * y) / sum(yr^2)
    res <- y - mean(y) - sl * yr
    se_bad <- sqrt(sum(res^2) / max(1, n_y - 2) / sum(yr^2))
    cov_v[j] <- (sl - 1.96 * se_bad <= true_sl[j]) && (true_sl[j] <= sl + 1.96 * se_bad)
  }
  mean(cov_v)
}

# -----------------------------------------------------------------------------
# Part 1: 95% Frequentist Coverage Across Progressively Harder Regimes (20 reps)
# -----------------------------------------------------------------------------
cov_rows <- vector("list", n_reps)
bias_rows <- vector("list", n_reps)

for (r in seq_len(n_reps)) {
  # (A) Standard Binomial JSDM WITH k=2 latent factors + spatial confounding (0.6)
  sim_std <- sim_jsdm(n_sites = 180, n_species = 18, n_covs = 3, n_traits = 2,
                      k_latent = 2, spatial_cov_corr = 0.6, family = "binomial", seed = 1000 + r)
  f_std <- jsdm(sim_std$Y, X = sim_std$X, traits = sim_std$traits, phylo = sim_std$phylo,
                coords = sim_std$coords, family = "binomial",
                partial_pooling = TRUE, max_rank = 4, ncores = ncores)
  ci_s_obs <- confint(f_std, "occupancy", level = 0.95, type = "observed")
  ci_s_snd <- confint(f_std, "occupancy", level = 0.95, type = "sandwich")
  tr_s <- as.numeric(sim_std$truth$beta)
  idx_sl_s <- ci_s_obs$predictor != "Intercept"

  # (B) Occupancy JSDM: Latent factors (k_sp=2, k_obs=2) + persistent waterbody RE (0.7)
  sim_lat <- sim_opportunistic_jsdm(
    n_sites = 140, n_years = 6, n_species = 18,
    n_observers = 25, n_visits = 3000, n_covs = 3, n_traits = 2,
    k_latent = 2, k_obs = 2, spatial_cov_corr = 0.0,
    site_re_sd = 0.7, mean_det_logit = -0.6, seed = 2000 + r
  )
  f_lat <- occ_jsdm(
    sim_lat$Y, site = sim_lat$visit_meta$site, year = sim_lat$visit_meta$year,
    week = sim_lat$visit_meta$week, observer = sim_lat$visit_meta$observer,
    X_occ = sim_lat$X_occ, X_det = sim_lat$X_det,
    traits = sim_lat$traits, phylo = sim_lat$phylo, coords = sim_lat$coords,
    partial_pooling = TRUE, site_re = TRUE, use_lbfgs = TRUE,
    max_rank = 4, max_obs_rank = 4, max_lbfgs = 120, n_outer_reml = 3,
    temporal_trends = TRUE, ncores = ncores
  )
  ci_l_o <- confint(f_lat, "occupancy", type = "observed"); ci_l_o <- ci_l_o[ci_l_o$predictor != "Intercept", ]
  ci_l_s <- confint(f_lat, "occupancy", type = "sandwich"); ci_l_s <- ci_l_s[ci_l_s$predictor != "Intercept", ]
  ci_l_t <- confint(f_lat, "trends", type = "sandwich")
  tr_l_bo <- as.numeric(sim_lat$truth$beta_occ[-1L, ])
  tr_l_sl <- get_true_trend_slope(sim_lat$truth$trends)

  # Naive presence-absence JSDM comparison on sim_lat (rising survey effort boom!)
  dat_lat <- prep_opportunistic_data(
    sim_lat$Y, site = sim_lat$visit_meta$site, year = sim_lat$visit_meta$year,
    X_occ = sim_lat$X_occ, coords = sim_lat$coords
  )
  yr_c <- dat_lat$unit_year - mean(seq_len(sim_lat$n_years))
  X_naive <- cbind(sim_lat$X_occ[dat_lat$unit_site, , drop = FALSE], year_sc = yr_c)
  f_naive <- jsdm(dat_lat$any_seen, X = X_naive, family = "binomial",
                  partial_pooling = FALSE, max_rank = 0, ncores = ncores)
  ci_nv <- confint(f_naive, "occupancy", type = "sandwich")
  ci_nv_env <- ci_nv[ci_nv$predictor %in% colnames(sim_lat$X_occ), ]
  nv_yr_slope <- as.numeric(f_naive$beta["year_sc", ])
  psi_hat <- predict_occupancy(f_lat)

  # (C) Occupancy JSDM: + Spatial Confounding (0.6)
  sim_cnf <- sim_opportunistic_jsdm(
    n_sites = 140, n_years = 6, n_species = 18,
    n_observers = 25, n_visits = 3200, n_covs = 3, n_traits = 2,
    k_latent = 2, k_obs = 2, spatial_cov_corr = 0.6,
    site_re_sd = 0.7, mean_det_logit = -0.6, seed = 3000 + r
  )
  f_cnf <- occ_jsdm(
    sim_cnf$Y, site = sim_cnf$visit_meta$site, year = sim_cnf$visit_meta$year,
    week = sim_cnf$visit_meta$week, observer = sim_cnf$visit_meta$observer,
    X_occ = sim_cnf$X_occ, X_det = sim_cnf$X_det,
    traits = sim_cnf$traits, phylo = sim_cnf$phylo, coords = sim_cnf$coords,
    partial_pooling = TRUE, site_re = TRUE, use_lbfgs = TRUE,
    max_rank = 4, max_obs_rank = 4, max_lbfgs = 120, n_outer_reml = 3,
    temporal_trends = TRUE, ncores = ncores
  )
  ci_c_o <- confint(f_cnf, "occupancy", type = "observed"); ci_c_o <- ci_c_o[ci_c_o$predictor != "Intercept", ]
  ci_c_s <- confint(f_cnf, "occupancy", type = "sandwich"); ci_c_s <- ci_c_s[ci_c_s$predictor != "Intercept", ]
  tr_c_bo <- as.numeric(sim_cnf$truth$beta_occ[-1L, ])

  # (D) HARDEST REGIME: Latent + Waterbody RE + Spatial Confounding (0.6) + Odonata-Level Low Det (-1.8, ~14%)
  sim_low <- sim_opportunistic_jsdm(
    n_sites = 140, n_years = 6, n_species = 18,
    n_observers = 25, n_visits = 4500, n_covs = 3, n_traits = 2,
    k_latent = 2, k_obs = 2, spatial_cov_corr = 0.6,
    site_re_sd = 0.7, mean_det_logit = -1.8, seed = 4000 + r
  )
  f_low <- occ_jsdm(
    sim_low$Y, site = sim_low$visit_meta$site, year = sim_low$visit_meta$year,
    week = sim_low$visit_meta$week, observer = sim_low$visit_meta$observer,
    X_occ = sim_low$X_occ, X_det = sim_low$X_det,
    traits = sim_low$traits, phylo = sim_low$phylo, coords = sim_low$coords,
    partial_pooling = TRUE, site_re = TRUE, use_lbfgs = TRUE,
    max_rank = 4, max_obs_rank = 4, max_lbfgs = 220, n_outer_reml = 3,
    temporal_trends = TRUE, ncores = ncores
  )
  ci_w_o <- confint(f_low, "occupancy", type = "observed"); ci_w_o <- ci_w_o[ci_w_o$predictor != "Intercept", ]
  ci_w_s <- confint(f_low, "occupancy", type = "sandwich"); ci_w_s <- ci_w_s[ci_w_s$predictor != "Intercept", ]
  ci_w_d <- confint(f_low, "detection", type = "sandwich"); ci_w_d <- ci_w_d[ci_w_d$predictor != "Intercept", ]
  ci_w_t <- confint(f_low, "trends", type = "sandwich")
  ci_w_to <- confint(f_low, "trends", type = "observed")
  ci_w_g <- confint(f_low, "traits")
  ig <- ci_w_g$predictor != "Intercept" & ci_w_g$trait != "Intercept"
  tr_w_bo <- as.numeric(sim_low$truth$beta_occ[-1L, ])
  tr_w_bd <- as.numeric(sim_low$truth$beta_det[-1L, ])
  tr_w_sl <- get_true_trend_slope(sim_low$truth$trends)
  tr_w_g  <- as.numeric(sim_low$truth$G_occ)

  cov_rows[[r]] <- data.frame(
    rep = r,
    std_obs = mean(ci_s_obs$lower[idx_sl_s] <= tr_s[idx_sl_s] & tr_s[idx_sl_s] <= ci_s_obs$upper[idx_sl_s]),
    std_sand = mean(ci_s_snd$lower[idx_sl_s] <= tr_s[idx_sl_s] & tr_s[idx_sl_s] <= ci_s_snd$upper[idx_sl_s]),
    occ_lat_obs = mean(ci_l_o$lower <= tr_l_bo & tr_l_bo <= ci_l_o$upper),
    occ_lat_sand = mean(ci_l_s$lower <= tr_l_bo & tr_l_bo <= ci_l_s$upper),
    occ_conf_obs = mean(ci_c_o$lower <= tr_c_bo & tr_c_bo <= ci_c_o$upper),
    occ_conf_sand = mean(ci_c_s$lower <= tr_c_bo & tr_c_bo <= ci_c_s$upper),
    occ_low_obs = mean(ci_w_o$lower <= tr_w_bo & tr_w_bo <= ci_w_o$upper),
    occ_low_sand = mean(ci_w_s$lower <= tr_w_bo & tr_w_bo <= ci_w_s$upper),
    det_low_sand = mean(ci_w_d$lower <= tr_w_bd & tr_w_bd <= ci_w_d$upper),
    trend_obs = mean(ci_w_to$lower <= tr_w_sl & tr_w_sl <= ci_w_to$upper),
    trend_sand = mean(ci_w_t$lower <= tr_w_sl & tr_w_sl <= ci_w_t$upper),
    trend_v010_bad = v010_trend_cov(f_low$temporal_trends, tr_w_sl),
    trait_G = mean(ci_w_g$lower[ig] <= tr_w_g[ig] & tr_w_g[ig] <= ci_w_g$upper[ig]),
    naive_env = mean(ci_nv_env$lower <= tr_l_bo & tr_l_bo <= ci_nv_env$upper),
    low_ksp = f_low$k_spatial,
    low_kobs = f_low$k_obs,
    low_R_cor = cor(as.numeric(f_low$R_sp), as.numeric(sim_low$truth$R_sp)),
    low_sigma_w = mean(f_low$sigma_w),
    low_converged = as.numeric(isTRUE(f_low$converged)),
    low_time = f_low$elapsed
  )

  bias_rows[[r]] <- data.frame(
    rep = r,
    occ_beta_cor = cor(as.numeric(f_lat$beta[-1L, ]), tr_l_bo),
    naive_beta_cor = cor(as.numeric(f_naive$beta[colnames(sim_lat$X_occ), ]), tr_l_bo),
    occ_beta_rmse = sqrt(mean((as.numeric(f_lat$beta[-1L, ]) - tr_l_bo)^2)),
    naive_beta_rmse = sqrt(mean((as.numeric(f_naive$beta[colnames(sim_lat$X_occ), ]) - tr_l_bo)^2)),
    occ_mean_bias = mean(psi_hat) - mean(sim_lat$truth$psi),
    naive_mean_bias = mean(dat_lat$any_seen) - mean(sim_lat$truth$psi),
    occ_trend_bias = mean(ci_l_t$slope_per_year - tr_l_sl),
    naive_trend_bias = mean(nv_yr_slope - tr_l_sl),
    occ_trend_cor = cor(ci_l_t$slope_per_year, tr_l_sl),
    naive_trend_cor = cor(nv_yr_slope, tr_l_sl),
    occ_time = f_lat$elapsed
  )
  if (r %% 5L == 0L) {
    cat(sprintf("  Completed coverage/bias replicate %d / %d\n", r, n_reps))
    flush.console()
  }
}

cov_df <- do.call(rbind, cov_rows)
bias_df <- do.call(rbind, bias_rows)

cat("\n--- Mean 95% Frequentist Coverage Across Hard Regimes (20 reps) ---\n")
print(round(colMeans(cov_df[, -1L]), 4))
cat("\n--- Bias & Recovery: occ_jsdm vs Naive JSDM (20 reps) ---\n")
print(round(colMeans(bias_df[, -1L]), 4))
flush.console()

# -----------------------------------------------------------------------------
# Part 2: Null Automatic Rank Recovery WITH Persistent Waterbody REs (20 reps)
# -----------------------------------------------------------------------------
rank_rows <- vector("list", n_reps)
for (r in seq_len(n_reps)) {
  s0 <- sim_opportunistic_jsdm(
    n_sites = 110, n_years = 5, n_species = 18,
    n_observers = 25, n_visits = 2200,
    k_latent = 0, k_obs = 0, site_re_sd = 0.7, mean_det_logit = -0.8,
    seed = 5000 + r
  )
  f0_sup <- occ_jsdm(s0$Y, site = s0$visit_meta$site, year = s0$visit_meta$year,
                     week = s0$visit_meta$week, observer = s0$visit_meta$observer,
                     X_occ = s0$X_occ, X_det = s0$X_det, coords = s0$coords,
                     ic = "support", site_re = TRUE, use_lbfgs = TRUE,
                     max_rank = 4, max_obs_rank = 4, max_lbfgs = 80, n_outer_reml = 2, ncores = ncores)
  f0_prd <- occ_jsdm(s0$Y, site = s0$visit_meta$site, year = s0$visit_meta$year,
                     week = s0$visit_meta$week, observer = s0$visit_meta$observer,
                     X_occ = s0$X_occ, X_det = s0$X_det, coords = s0$coords,
                     ic = "prediction", site_re = TRUE, use_lbfgs = TRUE,
                     max_rank = 4, max_obs_rank = 4, max_lbfgs = 80, n_outer_reml = 2, ncores = ncores)
  rank_rows[[r]] <- data.frame(
    rep = r,
    null_sup_ksp = f0_sup$k_spatial, null_sup_kobs = f0_sup$k_obs,
    null_prd_ksp = f0_prd$k_spatial, null_prd_kobs = f0_prd$k_obs,
    null_sigma_w = mean(f0_prd$sigma_w),
    sig_prd_ksp = cov_df$low_ksp[r], sig_prd_kobs = cov_df$low_kobs[r],
    sig_R_cor = cov_df$low_R_cor[r]
  )
}
rank_df <- do.call(rbind, rank_rows)
cat("\n--- Automatic Rank Selection WITH Persistent Waterbody REs (20 reps) ---\n")
print(round(colMeans(rank_df[, -1L]), 3))
flush.console()

# -----------------------------------------------------------------------------
# Part 3: 100-Replicate Composite-Null Universal Inference (zero_env = TRUE,
#         WITH spatial factors, observer factors, spatial confounding, site REs)
#         + 20-Replicate Site-Split Signal Power Test
# -----------------------------------------------------------------------------
cat(sprintf("\n--- Running %d-Replicate Composite-Null Universal Inference (by='site', null_mode='refit') ---\n", n_ui_null))
flush.console()
ui_null_fp <- logical(n_ui_null)
ui_null_loge <- numeric(n_ui_null)
tr_null_fp <- logical(n_ui_null)
tr_null_loge <- numeric(n_ui_null)
for (r in seq_len(n_ui_null)) {
  s_n <- sim_opportunistic_jsdm(
    n_sites = 120, n_years = 5, n_species = 16,
    n_observers = 20, n_visits = 2400, n_covs = 3,
    k_latent = 2, k_obs = 2, spatial_cov_corr = 0.6,
    site_re_sd = 0.7, mean_det_logit = -0.8, zero_env = TRUE,
    seed = 7000 + r
  )
  dat_n <- prep_opportunistic_data(
    s_n$Y, site = s_n$visit_meta$site, year = s_n$visit_meta$year,
    week = s_n$visit_meta$week, observer = s_n$visit_meta$observer,
    X_occ = s_n$X_occ, X_det = s_n$X_det, coords = s_n$coords
  )
  sp_n <- split_opportunistic_data(dat_n, frac_train = 0.65, by = "site", seed = 8000 + r)
  f_n <- occ_jsdm(sp_n$train, max_rank = 3, max_obs_rank = 3, site_re = TRUE,
                  use_lbfgs = TRUE, max_lbfgs = 80, n_outer_reml = 2, ncores = ncores)
  v_n <- validate_jsdm(f_n, sp_n$val, tests = "env", alpha = 0.05,
                       control = "FWER", null_mode = "refit", max_null_iter = 80)
  v_tr <- validate_jsdm(f_n, sp_n$val, train_data = sp_n$train, tests = "env",
                        alpha = 0.05, control = "FWER", null_mode = "train_refit", max_null_iter = 80)
  ui_null_fp[r] <- isTRUE(v_n$confirmed[1L])
  ui_null_loge[r] <- v_n$log_e[1L]
  tr_null_fp[r] <- isTRUE(v_tr$confirmed[1L])
  tr_null_loge[r] <- v_tr$log_e[1L]
  if (r %% 20L == 0L) {
    cat(sprintf("  Null UI replicate %3d / %d: val_refit FP = %d/%d (%.1f%%) | train_refit FP = %d/%d (%.1f%%)\n",
                r, n_ui_null, sum(ui_null_fp[1:r]), r, 100 * mean(ui_null_fp[1:r]),
                sum(tr_null_fp[1:r]), r, 100 * mean(tr_null_fp[1:r])))
    flush.console()
  }
}

ui_pow <- matrix(FALSE, n_reps, 4L,
                 dimnames = list(NULL, c("env", "phenology", "spatial", "observer")))
for (r in seq_len(n_reps)) {
  s_ui <- sim_opportunistic_jsdm(
    n_sites = 140, n_years = 6, n_species = 18,
    n_observers = 25, n_visits = 3200, n_covs = 3,
    k_latent = 2, k_obs = 2, spatial_cov_corr = 0.4,
    site_re_sd = 0.7, mean_det_logit = -0.6, seed = 9000 + r
  )
  dat_ui <- prep_opportunistic_data(
    s_ui$Y, site = s_ui$visit_meta$site, year = s_ui$visit_meta$year,
    week = s_ui$visit_meta$week, observer = s_ui$visit_meta$observer,
    X_occ = s_ui$X_occ, X_det = s_ui$X_det, coords = s_ui$coords
  )
  sp_ui <- split_opportunistic_data(dat_ui, frac_train = 0.65, by = "site", seed = 9500 + r)
  f_ui <- occ_jsdm(sp_ui$train, max_rank = 3, max_obs_rank = 3, site_re = TRUE,
                   use_lbfgs = TRUE, max_lbfgs = 90, n_outer_reml = 2, ncores = ncores)
  v_sig <- validate_jsdm(f_ui, sp_ui$val, train_data = sp_ui$train, alpha = 0.05,
                         control = "FWER", null_mode = "train_refit", max_null_iter = 80)
  ui_pow[r, "env"]       <- any(v_sig$confirmed[v_sig$term == "env_covariates"])
  ui_pow[r, "phenology"] <- any(v_sig$confirmed[v_sig$term == "phenology"])
  ui_pow[r, "spatial"]   <- any(v_sig$confirmed[v_sig$term == "spatial_factors"])
  ui_pow[r, "observer"]  <- any(v_sig$confirmed[v_sig$term == "observer_factors"])
}

cat(sprintf("\n--- Site-Split Validation Summary (alpha = 0.05 FWER) ---\n"))
cat(sprintf("Exact Composite-Null UI (val_refit, %d reps): %d / %d (%.1f%%; target <= 5%%) | median log_e = %.2f\n",
            n_ui_null, sum(ui_null_fp), n_ui_null, 100 * mean(ui_null_fp), median(ui_null_loge)))
cat(sprintf("Paired Site-Split Pred (train_refit, %d reps): %d / %d (%.1f%%; target <= 5%%) | median log_e = %.2f\n",
            n_ui_null, sum(tr_null_fp), n_ui_null, 100 * mean(tr_null_fp), median(tr_null_loge)))
cat("Signal confirmation power (train_refit, 20 reps):\n")
print(round(colMeans(ui_pow), 3))

# Save all benchmark results
saveRDS(list(cov = cov_df, bias = bias_df, rank = rank_df,
             ui_null_fp = ui_null_fp, ui_null_loge = ui_null_loge,
             tr_null_fp = tr_null_fp, tr_null_loge = tr_null_loge, ui_pow = ui_pow),
        file.path(out_dir, "sim_benchmark_results.rds"))
write.csv(cov_df, file.path(out_dir, "sim_coverage.csv"), row.names = FALSE)
write.csv(bias_df, file.path(out_dir, "sim_bias.csv"), row.names = FALSE)
write.csv(rank_df, file.path(out_dir, "sim_rank.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Build Publication-Quality 4-Panel Summary Figure (PNG + PDF)
# -----------------------------------------------------------------------------
base_th <- theme_minimal(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.2, color = "#0F2537"),
    plot.subtitle = element_text(size = 8.1, color = "#4A5568"),
    axis.title = element_text(size = 8.8, color = "#1A202C"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

# Panel A: Empirical 95% Coverage across all hard regimes!
cov_long <- data.frame(
  Parameter = factor(rep(c("Std JSDM\n(k=2, conf)", "Occ JSDM\n(k=2, RE)",
                           "Occ + Spat\nConfound", "Occ + Conf\n+ Low Det",
                           "Trends\n(Fisher v0.2)", "Trends\n(v0.1 heur.)",
                           "Naive JSDM\n(no det)"), each = n_reps),
                     levels = c("Std JSDM\n(k=2, conf)", "Occ JSDM\n(k=2, RE)",
                                "Occ + Spat\nConfound", "Occ + Conf\n+ Low Det",
                                "Trends\n(Fisher v0.2)", "Trends\n(v0.1 heur.)",
                                "Naive JSDM\n(no det)")),
  Coverage = c(cov_df$std_sand, cov_df$occ_lat_sand, cov_df$occ_conf_sand,
               cov_df$occ_low_sand, cov_df$trend_sand, cov_df$trend_v010_bad,
               cov_df$naive_env),
  Group = rep(c("autoJSDM v0.2", "autoJSDM v0.2", "autoJSDM v0.2", "autoJSDM v0.2",
                "autoJSDM v0.2", "Legacy/Naive", "Legacy/Naive"), each = n_reps)
)
pA <- ggplot(cov_long, aes(x = Parameter, y = 100 * Coverage, fill = Group)) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "#0F2537", linewidth = 0.7) +
  geom_boxplot(width = 0.56, alpha = 0.85, outlier.size = 1.1) +
  scale_fill_manual(values = c("autoJSDM v0.2" = "#00798C", "Legacy/Naive" = "#C84B31"), guide = "none") +
  coord_cartesian(ylim = c(20, 102)) +
  labs(title = "A. 95% Coverage Under Latent Factors, Confounding & Low Detection",
       subtitle = "20 replicates; GH waterbody REs + spatial Schur + exact Fisher trend SEs",
       x = NULL, y = "Empirical coverage (%)") +
  base_th + theme(axis.text.x = element_text(size = 7.0))

# Panel B: Bias under rising citizen-science effort
bias_long <- data.frame(
  Metric = factor(rep(c("Mean occupancy\nbias", "Interannual trend\nbias (effort boom)"), each = 2 * n_reps)),
  Method = factor(rep(rep(c("autoJSDM v0.2 (GH+L-BFGS)", "Naive JSDM"), each = n_reps), times = 2),
                  levels = c("autoJSDM v0.2 (GH+L-BFGS)", "Naive JSDM")),
  Bias = c(bias_df$occ_mean_bias, bias_df$naive_mean_bias,
           bias_df$occ_trend_bias, bias_df$naive_trend_bias)
)
pB <- ggplot(bias_long, aes(x = Metric, y = Bias, fill = Method)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#0F2537", linewidth = 0.7) +
  geom_boxplot(width = 0.55, position = position_dodge(0.68), alpha = 0.85, outlier.size = 1.1) +
  scale_fill_manual(values = c("autoJSDM v0.2 (GH+L-BFGS)" = "#00798C", "Naive JSDM" = "#C84B31"), name = NULL) +
  labs(title = "B. Imperfect-Detection Bias Removal (with Waterbody REs)",
       subtitle = "Naive JSDM underestimates occupancy and fabricates positive trends",
       x = NULL, y = "Estimation bias (Estimate - Truth)") +
  base_th

# Panel C: Automatic Rank Recovery WITH site_re_sd = 0.7 & low detection
rk_long <- data.frame(
  Regime = factor(rep(c("Null (k=0, RE=0.7)\nSpatial [pred]", "Null (k=0, RE=0.7)\nObserver [pred]",
                        "Hard Signal (k=2)\nSpatial [low det]", "Hard Signal (k=2)\nObserver [low det]"),
                      each = n_reps),
                  levels = c("Null (k=0, RE=0.7)\nSpatial [pred]", "Null (k=0, RE=0.7)\nObserver [pred]",
                             "Hard Signal (k=2)\nSpatial [low det]", "Hard Signal (k=2)\nObserver [low det]")),
  Selected = c(rank_df$null_prd_ksp, rank_df$null_prd_kobs,
               rank_df$sig_prd_ksp, rank_df$sig_prd_kobs),
  Truth = rep(c(0, 0, 2, 2), each = n_reps)
)
rk_sum <- aggregate(Selected ~ Regime + Truth, rk_long, function(z) c(m = mean(z), sd = sd(z)))
rk_sum <- data.frame(Regime = rk_sum$Regime, Truth = rk_sum$Truth,
                     Mean = rk_sum$Selected[, "m"], SD = rk_sum$Selected[, "sd"])
pC <- ggplot(rk_sum, aes(x = Regime, y = Mean)) +
  geom_col(fill = "#2E86AB", width = 0.55, alpha = 0.85) +
  geom_errorbar(aes(ymin = pmax(0, Mean - SD), ymax = Mean + SD), width = 0.18, color = "#0F2537") +
  geom_point(aes(y = Truth), shape = 18, size = 3.5, color = "#C84B31") +
  labs(title = "C. Automatic Latent-Rank Recovery (with Waterbody REs)",
       subtitle = "Bars = mean (+/- SD) selected rank; red diamonds = true rank",
       x = NULL, y = "Selected latent factors (k)") +
  base_th + theme(axis.text.x = element_text(size = 7.4))

# Panel D: 100-Rep Composite-Null Validation FWER & Signal Power
ui_df <- data.frame(
  Block = factor(c("Null UI\n(val_refit, 100)", "Null Pred\n(train_refit, 100)",
                   "Env\n(power)", "Phenology\n(power)", "Spatial LVs\n(power)", "Observer LVs\n(power)"),
                 levels = c("Null UI\n(val_refit, 100)", "Null Pred\n(train_refit, 100)",
                            "Env\n(power)", "Phenology\n(power)", "Spatial LVs\n(power)", "Observer LVs\n(power)")),
  Rate = 100 * c(mean(ui_null_fp), mean(tr_null_fp), colMeans(ui_pow)),
  Kind = c("Error", "Error", "Power", "Power", "Power", "Power")
)
pD <- ggplot(ui_df, aes(x = Block, y = Rate, fill = Kind)) +
  geom_col(width = 0.56, alpha = 0.88) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "#C84B31", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", Rate)), vjust = -0.35, size = 3.0, fontface = "bold", color = "#0F2537") +
  scale_fill_manual(values = c("Error" = "#C84B31", "Power" = "#00798C"), guide = "none") +
  coord_cartesian(ylim = c(0, 114)) +
  labs(title = "D. Site-Split Composite-Null Universal Inference (FWER <= 0.05)",
       subtitle = "Composite-null L-BFGS refit on held-out sites with active LVs & waterbody REs",
       x = NULL, y = "Rejection / confirmation rate (%)") +
  base_th + theme(axis.text.x = element_text(size = 7.4))

save_quad <- function(file_path, is_pdf = FALSE) {
  if (is_pdf) grDevices::pdf(file_path, width = 12.0, height = 8.4)
  else grDevices::png(file_path, width = 12.0, height = 8.4, units = "in", res = 300)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
  print(pA, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(pB, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(pC, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pD, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
  grDevices::dev.off()
}
save_quad(file.path(out_dir, "fig1_simulation_benchmarks.png"), FALSE)
save_quad(file.path(out_dir, "fig1_simulation_benchmarks.pdf"), TRUE)
cat("Saved fig1_simulation_benchmarks.png and .pdf successfully!\n")
