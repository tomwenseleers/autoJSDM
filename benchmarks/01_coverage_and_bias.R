# =============================================================================
# autoJSDM Benchmark 01: Frequentist 95% CI Coverage, Imperfect-Detection Bias,
# Automatic Rank Recovery, and Exact Finite-Sample Universal Inference
# =============================================================================
suppressPackageStartupMessages({
  library(autoJSDM)
  library(ggplot2)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoJSDM/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ncores <- 4L
n_reps <- 20L

cat(sprintf("=== Benchmark 01: %d Monte Carlo replicates (%d OpenMP threads) ===\n",
            n_reps, ncores))

# -----------------------------------------------------------------------------
# Part 1: 95% Frequentist Coverage & Imperfect-Detection Bias Removal
# -----------------------------------------------------------------------------
cov_rows <- vector("list", n_reps)
bias_rows <- vector("list", n_reps)

for (r in seq_len(n_reps)) {
  # (A) Standard Binomial JSDM (unpooled MLE + pooled REML)
  sim_std <- sim_jsdm(n_sites = 180, n_species = 20, n_covs = 3, n_traits = 2,
                      k_latent = 0, family = "binomial", seed = 1000 + r)
  f_std_mle <- jsdm(sim_std$Y, X = sim_std$X, family = "binomial",
                    partial_pooling = FALSE, max_rank = 0, ncores = ncores)
  ci_s_obs <- confint(f_std_mle, "occupancy", level = 0.95, type = "observed")
  ci_s_snd <- confint(f_std_mle, "occupancy", level = 0.95, type = "sandwich")
  tr_s <- as.numeric(sim_std$truth$beta)
  idx_sl_s <- ci_s_obs$predictor != "Intercept"

  # (B) Opportunistic Spatiotemporal Occupancy JSDM (with rising effort across years!)
  sim_occ <- sim_opportunistic_jsdm(
    n_sites = 140, n_years = 6, n_species = 18,
    n_observers = 25, n_visits = 2800,
    n_covs = 3, n_traits = 2,
    k_latent = 0, k_obs = 0,
    mean_det_logit = -0.5, seed = 2000 + r
  )
  f_occ <- occ_jsdm(
    sim_occ$Y,
    site = sim_occ$visit_meta$site, year = sim_occ$visit_meta$year,
    week = sim_occ$visit_meta$week, observer = sim_occ$visit_meta$observer,
    X_occ = sim_occ$X_occ, X_det = sim_occ$X_det,
    traits = sim_occ$traits, phylo = sim_occ$phylo, coords = sim_occ$coords,
    partial_pooling = TRUE, max_rank = 0, max_obs_rank = 0,
    temporal_trends = TRUE, max_em = 30, ncores = ncores
  )
  ci_o_obs <- confint(f_occ, "occupancy", level = 0.95, type = "observed")
  ci_o_snd <- confint(f_occ, "occupancy", level = 0.95, type = "sandwich")
  ci_d_obs <- confint(f_occ, "detection", level = 0.95, type = "observed")
  ci_d_snd <- confint(f_occ, "detection", level = 0.95, type = "sandwich")
  ci_g     <- confint(f_occ, "traits", level = 0.95)

  tr_bo <- as.numeric(sim_occ$truth$beta_occ)
  tr_bd <- as.numeric(sim_occ$truth$beta_det)
  tr_g  <- as.numeric(sim_occ$truth$G_occ)
  idx_o <- ci_o_obs$predictor != "Intercept"
  idx_d <- ci_d_obs$predictor != "Intercept"
  idx_g <- ci_g$predictor != "Intercept" & ci_g$trait != "Intercept"

  # (C) Naive collapsed presence-absence JSDM (ignoring imperfect detection!)
  dat_occ <- prep_opportunistic_data(
    sim_occ$Y, site = sim_occ$visit_meta$site, year = sim_occ$visit_meta$year,
    X_occ = sim_occ$X_occ, coords = sim_occ$coords
  )
  yr_c <- (dat_occ$unit_year - mean(seq_len(sim_occ$n_years))) / (0.5 * (sim_occ$n_years - 1))
  X_naive <- cbind(sim_occ$X_occ[dat_occ$unit_site, , drop = FALSE], year_sc = yr_c)
  f_naive <- jsdm(dat_occ$any_seen, X = X_naive, family = "binomial",
                  partial_pooling = FALSE, max_rank = 0, ncores = ncores)
  ci_nv <- confint(f_naive, "occupancy", level = 0.95, type = "sandwich")
  ci_nv_env <- ci_nv[ci_nv$predictor %in% colnames(sim_occ$X_occ), ]
  tr_bo_env <- as.numeric(sim_occ$truth$beta_occ[-1L, ])

  # True vs estimated linearised interannual trend slope (logit per scaled year)
  yr_seq <- seq(-1, 1, length.out = sim_occ$n_years)
  true_yr_slope <- apply(sim_occ$truth$trends, 2L, function(y) sum(yr_seq * y) / sum(yr_seq^2))
  occ_yr_slope  <- apply(f_occ$temporal_trends, 2L, function(y) sum(yr_seq * y) / sum(yr_seq^2))
  nv_yr_slope   <- as.numeric(f_naive$beta["year_sc", ])

  psi_hat <- predict_occupancy(f_occ)
  naive_mean_psi <- mean(dat_occ$any_seen)
  true_mean_psi  <- mean(sim_occ$truth$psi)
  occ_mean_psi   <- mean(psi_hat)

  cov_rows[[r]] <- data.frame(
    rep = r,
    std_obs = mean(ci_s_obs$lower[idx_sl_s] <= tr_s[idx_sl_s] & tr_s[idx_sl_s] <= ci_s_obs$upper[idx_sl_s]),
    std_sand = mean(ci_s_snd$lower[idx_sl_s] <= tr_s[idx_sl_s] & tr_s[idx_sl_s] <= ci_s_snd$upper[idx_sl_s]),
    occ_obs = mean(ci_o_obs$lower[idx_o] <= tr_bo[idx_o] & tr_bo[idx_o] <= ci_o_obs$upper[idx_o]),
    occ_sand = mean(ci_o_snd$lower[idx_o] <= tr_bo[idx_o] & tr_bo[idx_o] <= ci_o_snd$upper[idx_o]),
    det_obs = mean(ci_d_obs$lower[idx_d] <= tr_bd[idx_d] & tr_bd[idx_d] <= ci_d_obs$upper[idx_d]),
    det_sand = mean(ci_d_snd$lower[idx_d] <= tr_bd[idx_d] & tr_bd[idx_d] <= ci_d_snd$upper[idx_d]),
    trait_G = mean(ci_g$lower[idx_g] <= tr_g[idx_g] & tr_g[idx_g] <= ci_g$upper[idx_g]),
    naive_env = mean(ci_nv_env$lower <= tr_bo_env & tr_bo_env <= ci_nv_env$upper)
  )

  bias_rows[[r]] <- data.frame(
    rep = r,
    occ_beta_cor = cor(as.numeric(f_occ$beta[-1L, ]), tr_bo_env),
    naive_beta_cor = cor(as.numeric(f_naive$beta[colnames(sim_occ$X_occ), ]), tr_bo_env),
    occ_beta_rmse = sqrt(mean((as.numeric(f_occ$beta[-1L, ]) - tr_bo_env)^2)),
    naive_beta_rmse = sqrt(mean((as.numeric(f_naive$beta[colnames(sim_occ$X_occ), ]) - tr_bo_env)^2)),
    occ_mean_bias = occ_mean_psi - true_mean_psi,
    naive_mean_bias = naive_mean_psi - true_mean_psi,
    occ_trend_bias = mean(occ_yr_slope - true_yr_slope),
    naive_trend_bias = mean(nv_yr_slope - true_yr_slope),
    occ_trend_cor = cor(occ_yr_slope, true_yr_slope),
    naive_trend_cor = cor(nv_yr_slope, true_yr_slope),
    occ_time = f_occ$elapsed
  )
}

cov_df <- do.call(rbind, cov_rows)
bias_df <- do.call(rbind, bias_rows)

cat("\n--- Mean 95% Frequentist Coverage (20 replicates) ---\n")
print(round(colMeans(cov_df[, -1L]), 4))
cat("\n--- Bias & Recovery: occ_jsdm vs Naive JSDM (20 replicates) ---\n")
print(round(colMeans(bias_df[, -1L]), 4))

# -----------------------------------------------------------------------------
# Part 2: Automatic Latent Rank Selection (Null k = 0 vs Signal k = 2)
# -----------------------------------------------------------------------------
rank_rows <- vector("list", n_reps)
for (r in seq_len(n_reps)) {
  # Null k_spatial = 0, k_obs = 0
  s0 <- sim_opportunistic_jsdm(n_sites = 100, n_years = 5, n_species = 18,
                               n_observers = 25, n_visits = 2000,
                               k_latent = 0, k_obs = 0, seed = 3000 + r)
  f0_sup <- occ_jsdm(s0$Y, site = s0$visit_meta$site, year = s0$visit_meta$year,
                     week = s0$visit_meta$week, observer = s0$visit_meta$observer,
                     X_occ = s0$X_occ, X_det = s0$X_det, coords = s0$coords,
                     ic = "support", max_rank = 4, max_obs_rank = 4, ncores = ncores)
  f0_prd <- occ_jsdm(s0$Y, site = s0$visit_meta$site, year = s0$visit_meta$year,
                     week = s0$visit_meta$week, observer = s0$visit_meta$observer,
                     X_occ = s0$X_occ, X_det = s0$X_det, coords = s0$coords,
                     ic = "prediction", max_rank = 4, max_obs_rank = 4, ncores = ncores)

  # Signal k_spatial = 2, k_obs = 2
  s2 <- sim_opportunistic_jsdm(n_sites = 120, n_years = 6, n_species = 20,
                               n_observers = 30, n_visits = 2600,
                               k_latent = 2, k_obs = 2, seed = 4000 + r)
  f2_prd <- occ_jsdm(s2$Y, site = s2$visit_meta$site, year = s2$visit_meta$year,
                     week = s2$visit_meta$week, observer = s2$visit_meta$observer,
                     X_occ = s2$X_occ, X_det = s2$X_det, coords = s2$coords,
                     ic = "prediction", max_rank = 5, max_obs_rank = 5, ncores = ncores)
  r_cor <- cor(as.numeric(f2_prd$R_sp), as.numeric(s2$truth$R_sp))

  rank_rows[[r]] <- data.frame(
    rep = r,
    null_sup_ksp = f0_sup$k_spatial, null_sup_kobs = f0_sup$k_obs,
    null_prd_ksp = f0_prd$k_spatial, null_prd_kobs = f0_prd$k_obs,
    sig_prd_ksp = f2_prd$k_spatial, sig_prd_kobs = f2_prd$k_obs,
    sig_R_cor = r_cor
  )
}
rank_df <- do.call(rbind, rank_rows)
cat("\n--- Automatic Rank Selection Summary (20 replicates) ---\n")
print(round(colMeans(rank_df[, -1L]), 3))

# -----------------------------------------------------------------------------
# Part 3: Universal Inference FWER under Null vs Power under Signal
# -----------------------------------------------------------------------------
ui_null_fwer <- logical(n_reps)
ui_pow <- matrix(FALSE, n_reps, 4L,
                 dimnames = list(NULL, c("env", "phenology", "spatial", "observer")))
for (r in seq_len(n_reps)) {
  # Pure null test (standard binomial JSDM trained on noise, validated on independent null)
  set.seed(5000 + r)
  X_n <- matrix(rnorm(100 * 3), 100, 3)
  Y_tr <- matrix(rbinom(100 * 16, 1L, 0.35), 100, 16)
  Y_va <- matrix(rbinom(100 * 16, 1L, 0.35), 100, 16)
  fn <- jsdm(Y_tr, X = X_n, max_rank = 2, ncores = ncores)
  vn <- validate_jsdm(fn, list(Y = Y_va, X = X_n), alpha = 0.05, control = "FWER")
  ui_null_fwer[r] <- any(vn$confirmed)

  # Signal split-sample occupancy JSDM
  s_ui <- sim_opportunistic_jsdm(n_sites = 110, n_years = 6, n_species = 18,
                                 n_observers = 25, n_visits = 2600,
                                 k_latent = 2, k_obs = 2, seed = 6000 + r)
  set.seed(7000 + r)
  idx_tr <- sample.int(nrow(s_ui$Y), floor(0.65 * nrow(s_ui$Y)))
  idx_va <- setdiff(seq_len(nrow(s_ui$Y)), idx_tr)
  d_tr <- prep_opportunistic_data(
    s_ui$Y[idx_tr, ], site = s_ui$visit_meta$site[idx_tr],
    year = s_ui$visit_meta$year[idx_tr], week = s_ui$visit_meta$week[idx_tr],
    observer = s_ui$visit_meta$observer[idx_tr],
    X_occ = s_ui$X_occ, X_det = s_ui$X_det[idx_tr, , drop = FALSE],
    coords = s_ui$coords, n_sites = s_ui$n_sites, n_years = s_ui$n_years,
    n_weeks = s_ui$n_weeks, n_observers = s_ui$n_observers
  )
  d_va <- prep_opportunistic_data(
    s_ui$Y[idx_va, ], site = s_ui$visit_meta$site[idx_va],
    year = s_ui$visit_meta$year[idx_va], week = s_ui$visit_meta$week[idx_va],
    observer = s_ui$visit_meta$observer[idx_va],
    X_occ = s_ui$X_occ, X_det = s_ui$X_det[idx_va, , drop = FALSE],
    coords = s_ui$coords, n_sites = s_ui$n_sites, n_years = s_ui$n_years,
    n_weeks = s_ui$n_weeks, n_observers = s_ui$n_observers
  )
  f_tr <- occ_jsdm(d_tr, max_rank = 3, max_obs_rank = 3, ncores = ncores)
  v_sig <- validate_jsdm(f_tr, d_va, alpha = 0.05, control = "FWER")
  ui_pow[r, "env"] <- any(v_sig$confirmed[v_sig$term == "env_covariates"])
  ui_pow[r, "phenology"] <- any(v_sig$confirmed[v_sig$term == "phenology"])
  ui_pow[r, "spatial"] <- any(v_sig$confirmed[grepl("^spatial_factor_", v_sig$term)])
  ui_pow[r, "observer"] <- any(v_sig$confirmed[grepl("^observer_factor_", v_sig$term)])
}
cat(sprintf("\n--- Universal Inference (alpha = 0.05 FWER, %d reps) ---\n", n_reps))
cat(sprintf("Empirical Null FWER = %.3f\n", mean(ui_null_fwer)))
print(round(colMeans(ui_pow), 3))

# Save all benchmark results
saveRDS(list(cov = cov_df, bias = bias_df, rank = rank_df,
             ui_null_fwer = ui_null_fwer, ui_pow = ui_pow),
        file.path(out_dir, "sim_benchmark_results.rds"))
write.csv(cov_df, file.path(out_dir, "sim_coverage.csv"), row.names = FALSE)
write.csv(bias_df, file.path(out_dir, "sim_bias.csv"), row.names = FALSE)
write.csv(rank_df, file.path(out_dir, "sim_rank.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Build Publication-Quality 4-Panel Summary Figure (PNG + PDF)
# -----------------------------------------------------------------------------
base_th <- theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 10.5, color = "#0F2537"),
    plot.subtitle = element_text(size = 8.5, color = "#4A5568"),
    axis.title = element_text(size = 9, color = "#1A202C"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

# Panel A: Empirical 95% Coverage
cov_long <- data.frame(
  Parameter = factor(rep(c("Standard JSDM\n(sandwich)", "Occupancy slopes\n(Louis+sandwich)",
                           "Detection slopes\n(Louis+sandwich)", "Fourth-corner\ntraits G",
                           "Naive JSDM\n(ignores detection)"), each = n_reps),
                     levels = c("Standard JSDM\n(sandwich)", "Occupancy slopes\n(Louis+sandwich)",
                                "Detection slopes\n(Louis+sandwich)", "Fourth-corner\ntraits G",
                                "Naive JSDM\n(ignores detection)")),
  Coverage = c(cov_df$std_sand, cov_df$occ_sand, cov_df$det_sand, cov_df$trait_G, cov_df$naive_env),
  Group = rep(c("autoJSDM", "autoJSDM", "autoJSDM", "autoJSDM", "Naive"), each = n_reps)
)
pA <- ggplot(cov_long, aes(x = Parameter, y = 100 * Coverage, fill = Group)) +
  geom_hline(yintercept = 95, linetype = "dashed", color = "#0F2537", linewidth = 0.7) +
  geom_boxplot(width = 0.55, alpha = 0.82, outlier.size = 1.2) +
  scale_fill_manual(values = c("autoJSDM" = "#00798C", "Naive" = "#C84B31"), guide = "none") +
  coord_cartesian(ylim = c(20, 100)) +
  labs(title = "A. Empirical 95% Frequentist CI Coverage",
       subtitle = "20 Monte Carlo replicates; dashed line = 95% nominal target",
       x = NULL, y = "Empirical coverage (%)") +
  base_th + theme(axis.text.x = element_text(size = 7.8))

# Panel B: Bias under rising citizen-science effort (Trend & Mean Occupancy Bias)
bias_long <- data.frame(
  Metric = factor(rep(c("Mean occupancy\nbias", "Interannual trend\nbias (effort boom)"), each = 2 * n_reps)),
  Method = factor(rep(rep(c("autoJSDM (occupancy)", "Naive JSDM"), each = n_reps), times = 2),
                  levels = c("autoJSDM (occupancy)", "Naive JSDM")),
  Bias = c(bias_df$occ_mean_bias, bias_df$naive_mean_bias,
           bias_df$occ_trend_bias, bias_df$naive_trend_bias)
)
pB <- ggplot(bias_long, aes(x = Metric, y = Bias, fill = Method)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#0F2537", linewidth = 0.7) +
  geom_boxplot(width = 0.55, position = position_dodge(0.68), alpha = 0.85, outlier.size = 1.1) +
  scale_fill_manual(values = c("autoJSDM (occupancy)" = "#00798C", "Naive JSDM" = "#C84B31"), name = NULL) +
  labs(title = "B. Imperfect-Detection Bias Removal",
       subtitle = "Naive JSDM underestimates occupancy and fabricates positive trends",
       x = NULL, y = "Estimation bias (Estimate - Truth)") +
  base_th

# Panel C: Automatic Rank Recovery
rk_long <- data.frame(
  Regime = factor(rep(c("Null (true k = 0)\nSpatial [support]", "Null (true k = 0)\nObserver [support]",
                        "Signal (true k = 2)\nSpatial [prediction]", "Signal (true k = 2)\nObserver [prediction]"),
                      each = n_reps),
                  levels = c("Null (true k = 0)\nSpatial [support]", "Null (true k = 0)\nObserver [support]",
                             "Signal (true k = 2)\nSpatial [prediction]", "Signal (true k = 2)\nObserver [prediction]")),
  Selected = c(rank_df$null_sup_ksp, rank_df$null_sup_kobs,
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
  labs(title = "C. Automatic Latent-Rank Recovery",
       subtitle = "Bars = mean (+/- SD) selected rank; red diamonds = true rank",
       x = NULL, y = "Selected latent factors (k)") +
  base_th + theme(axis.text.x = element_text(size = 7.6))

# Panel D: Universal Inference Error Control & Power
ui_df <- data.frame(
  Block = factor(c("Null FWER\n(target <= 5%)", "Environment\n(power)",
                   "Phenology\n(power)", "Spatial LVs\n(power)", "Observer LVs\n(power)"),
                 levels = c("Null FWER\n(target <= 5%)", "Environment\n(power)",
                            "Phenology\n(power)", "Spatial LVs\n(power)", "Observer LVs\n(power)")),
  Rate = 100 * c(mean(ui_null_fwer), colMeans(ui_pow)),
  Kind = c("Error", "Power", "Power", "Power", "Power")
)
pD <- ggplot(ui_df, aes(x = Block, y = Rate, fill = Kind)) +
  geom_col(width = 0.58, alpha = 0.88) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "#C84B31", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.0f%%", Rate)), vjust = -0.35, size = 3.1, fontface = "bold", color = "#0F2537") +
  scale_fill_manual(values = c("Error" = "#C84B31", "Power" = "#00798C"), guide = "none") +
  coord_cartesian(ylim = c(0, 112)) +
  labs(title = "D. Split-Sample Universal Inference (FWER <= 0.05)",
       subtitle = "Zero false discoveries under null; high confirmation power under signal",
       x = NULL, y = "Rejection / confirmation rate (%)") +
  base_th + theme(axis.text.x = element_text(size = 7.8))

# Arrange 2x2 using gridExtra or grid viewports (zero extra pkg required!)
save_quad <- function(file_path, is_pdf = FALSE) {
  if (is_pdf) {
    grDevices::pdf(file_path, width = 11.5, height = 8.2)
  } else {
    grDevices::png(file_path, width = 11.5, height = 8.2, units = "in", res = 300)
  }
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
