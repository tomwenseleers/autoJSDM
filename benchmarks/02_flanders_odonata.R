# =============================================================================
# autoJSDM v0.2.0 Benchmark 02: Fully Converged Flanders Odonata Case Study
# Public desensitized citizen-science dataset (Fajgenblat et al. 2025,
# Ecology Letters: linked_sightings_desensitized.csv; week-aggregated,
# scrambled user IDs, 112,576 checklists, 6,092 waterbodies, 50 species,
# 15 years [2009-2023], 441 observers; predicting across 93,135 waterbodies)
# =============================================================================
suppressPackageStartupMessages({
  library(autoJSDM)
  library(ape)
  library(mgcv)
  library(ggplot2)
})

data_dir <- "C:/Users/bherr/.gemini/antigravity/brain/eec9ced2-2538-4bd1-a98a-105558a50c3c/scratch/opportunisticJSDM/F3_Application/Data"
out_dir  <- "C:/Users/bherr/Documents/Github/autoJSDM/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ncores <- 8L

t_prep0 <- proc.time()[3]
cat("=== Loading public desensitized Flanders Odonata data (Fajgenblat et al. 2025) ===\n")
wb_meta <- read.csv(file.path(data_dir, "waterbodies_metadata.csv"))
wb_lc   <- read.csv(file.path(data_dir, "waterbodies_landcover.csv"))
sp_meta <- read.csv(file.path(data_dir, "species_metadata.csv"), sep = ";",
                    stringsAsFactors = FALSE, fileEncoding = "latin1")
sight   <- read.csv(file.path(data_dir, "linked_sightings_desensitized.csv"),
                    stringsAsFactors = FALSE)

cat(sprintf("Raw records: %d sightings | %d total waterbodies | %d species\n",
            nrow(sight), nrow(wb_meta), nrow(sp_meta)))

sp_levels <- sort(unique(sight$Species))
S <- length(sp_levels)
visit_key <- paste(sight$waterbody, sight$year, sight$week, sight$scrambled_user_id, sep = "_")
u_idx <- !duplicated(visit_key)
visits_all <- sight[u_idx, c("waterbody", "year", "week", "scrambled_user_id")]
rownames(visits_all) <- NULL

obs_cnt <- table(visits_all$scrambled_user_id)
keep_obs <- names(obs_cnt)[obs_cnt >= 75L]
v1 <- visits_all[as.character(visits_all$scrambled_user_id) %in% keep_obs, ]
wb_cnt <- table(v1$waterbody)
keep_wb <- names(wb_cnt)[wb_cnt > 2L]
v2 <- v1[as.character(v1$waterbody) %in% keep_wb, ]

ord_v <- order(v2$waterbody, v2$year, v2$week, v2$scrambled_user_id)
v2 <- v2[ord_v, , drop = FALSE]
rownames(v2) <- NULL
V_n <- nrow(v2)

v2_key <- paste(v2$waterbody, v2$year, v2$week, v2$scrambled_user_id, sep = "_")
m_row <- match(visit_key, v2_key)
ok <- !is.na(m_row)
m_col <- match(sight$Species[ok], sp_levels)
Y <- matrix(0.0, nrow = V_n, ncol = S)
Y[cbind(m_row[ok], m_col)] <- 1.0
clean_sp <- gsub("^Sp\\.", "", sp_levels)
clean_sp <- gsub("_", " ", clean_sp)
colnames(Y) <- clean_sp

wb_levels <- sort(unique(v2$waterbody))
yr_levels <- sort(unique(v2$year))
obs_levels <- sort(unique(v2$scrambled_user_id))
site_idx <- match(v2$waterbody, wb_levels)
year_idx <- match(v2$year, yr_levels)
obs_idx  <- match(v2$scrambled_user_id, obs_levels)
week_idx <- as.integer(v2$week)

listlen <- rowSums(Y)
X_det <- cbind(
  Singleton_list = as.numeric(listlen == 1),
  Short_list     = as.numeric(listlen %in% 2:4)
)

log_area <- log(wb_meta$Area)
area_sc <- (log_area - mean(log_area)) / (max(log_area) - min(log_area))
lc_cols <- setdiff(colnames(wb_lc), c("waterbody", "Agricultural.land"))
X_all93k <- cbind(Area = area_sc, as.matrix(wb_lc[, lc_cols, drop = FALSE]))
colnames(X_all93k) <- gsub("\\.", " ", colnames(X_all93k))
coords_all93k <- as.matrix(wb_meta[, c("X", "Y")])

wb_pos <- match(wb_levels, wb_meta$waterbody)
X_occ_vis <- X_all93k[wb_pos, , drop = FALSE]
coords_vis <- coords_all93k[wb_pos, , drop = FALSE]

sp_meta <- sp_meta[match(clean_sp, sp_meta$Species), , drop = FALSE]
stopifnot(!any(is.na(sp_meta$Species)))
sub_means <- tapply(sp_meta$Body_size, sp_meta$Suborder, mean, na.rm = TRUE)
sp_meta$Body_size_scaled <- sp_meta$Body_size - as.numeric(sub_means[sp_meta$Suborder])
trait_cols <- c("Body_size_scaled", "Migratory", "Permanent_ponds",
                "Nutrient_level", "Antipredation_index", "STI")
Tr_mat <- scale(as.matrix(sp_meta[, trait_cols]))
colnames(Tr_mat) <- c("Body size", "Migratory", "Permanent ponds",
                      "Nutrient level", "Antipredation", "Thermal index (STI)")
rownames(Tr_mat) <- clean_sp

sp_us <- gsub(" ", "_", clean_sp)
sp_tax <- data.frame(
  Order       = factor(sp_meta$Order),
  Suborder    = factor(sp_meta$Suborder),
  Superfamily = factor(sp_meta$Superfamily),
  Family      = factor(sp_meta$Family),
  Genus       = factor(sp_meta$Genus),
  Species     = factor(sp_us)
)
tree <- ape::as.phylo(~ Order/Suborder/Superfamily/Family/Genus/Species,
                      data = sp_tax, collapse = FALSE)
tree$edge.length <- rep(1, nrow(tree$edge))
C_phylo <- ape::vcv(tree, corr = TRUE)[sp_us, sp_us]
dimnames(C_phylo) <- list(clean_sp, clean_sp)

phen_bf <- mgcv::cSplineDes(1:53, seq(1, 53, length.out = 11))

dat_full <- prep_opportunistic_data(
  Y = Y, site = site_idx, year = year_idx, week = week_idx, observer = obs_idx,
  X_occ = X_occ_vis, X_det = X_det, traits = Tr_mat, phylo = C_phylo,
  coords = coords_vis, n_sites = length(wb_levels), n_years = length(yr_levels),
  n_weeks = 53L, n_observers = length(obs_levels)
)
dat_full$phenology_bf <- phen_bf

t_prep <- proc.time()[3] - t_prep0
cat(sprintf("Prepared in %.2f s: %d visits | %d site-year units | %d waterbodies | %d years (%d-%d) | %d observers | %d species\n",
            t_prep, dat_full$n_visits, dat_full$n_units, dat_full$n_sites,
            dat_full$n_years, min(yr_levels), max(yr_levels),
            dat_full$n_observers, dat_full$n_species))
flush.console()

# -----------------------------------------------------------------------------
# 1. Fit FULL CONVERGED v0.2.0 Flanders Odonata Occupancy JSDM!
#    - Exact 9-pt GH waterbody random effects (site_re = TRUE)
#    - Finer 14x14 spatial B-spline grid (~20 km spacing) with REML length-scales
#    - Uncapped rank limits (max_rank = 20, max_obs_rank = 25, max_st_rank = 4)
#    - C++17 OpenMP L-BFGS to full convergence (tol = 1e-6, max_lbfgs = 250)
# -----------------------------------------------------------------------------
cat(sprintf("\n=== Fitting autoJSDM v0.2.0 (GH waterbody RE + REML + C++ L-BFGS, %d threads) ===\n", ncores))
flush.console()
fit <- occ_jsdm(
  dat_full,
  ic = "prediction",
  max_rank = 25L,
  max_obs_rank = 35L,
  max_st_rank = 6L,
  n_spatial_knots = 14L,
  n_phenology_knots = 10L,
  partial_pooling = TRUE,
  spatial_smooth = TRUE,
  temporal_trends = TRUE,
  site_re = TRUE,
  use_lbfgs = TRUE,
  max_lbfgs = 250L,
  n_outer_reml = 3L,
  tol = 1e-6,
  ncores = ncores,
  verbose = TRUE
)
print(fit)
summary(fit)
cat(sprintf("\nConvergence diagnostics: converged = %s | lbfgs_iters = %d | grad_inf = %.3e | final delta_ll = %.4f\n",
            fit$converged, fit$lbfgs_iters, fit$grad_inf,
            if (length(fit$em_trace) >= 2) diff(tail(fit$em_trace, 2)) else NA_real_))
cat(sprintf("Rank cap status: hit_spatial_cap = %s (k_sp = %d) | hit_obs_cap = %s (k_obs = %d) | k_st = %d\n",
            fit$hit_spatial_cap, fit$k_spatial, fit$hit_obs_cap, fit$k_obs, fit$k_st))
cat("REML spatial smoothness lam_sp:", round(fit$lam_spatial, 3), "\n")
cat("REML spatial edf:", round(fit$spatial_edf, 2), "\n")
cat(sprintf("Waterbody RE sigma_w: median = %.3f | mean = %.3f | IQR = [%.3f, %.3f] | range = [%.3f, %.3f]\n",
            median(fit$sigma_w), mean(fit$sigma_w),
            quantile(fit$sigma_w, 0.25), quantile(fit$sigma_w, 0.75),
            min(fit$sigma_w), max(fit$sigma_w)))
flush.console()

# -----------------------------------------------------------------------------
# 2. Site-Level 80/20 Split Exact Composite-Null Universal Inference!
#    (Completely disjoint waterbodies between train & validation; composite-null
#     MLE refitted via compiled C++17 L-BFGS on validation waterbodies!)
# -----------------------------------------------------------------------------
cat("\n=== Running Site-Level 80/20 Split Exact Composite-Null Universal Inference ===\n")
flush.console()
sp_fl <- split_opportunistic_data(dat_full, frac_train = 0.80, by = "site", seed = 2025)
cat(sprintf("Site split: %d train waterbodies (%d visits) | %d val waterbodies (%d visits) | overlap = %d sites\n",
            length(sp_fl$train_sites), sp_fl$train$n_visits,
            length(sp_fl$val_sites), sp_fl$val$n_visits,
            length(intersect(sp_fl$train_sites, sp_fl$val_sites))))
flush.console()

fit_tr <- occ_jsdm(
  sp_fl$train,
  ic = "prediction",
  max_rank = 25L, max_obs_rank = 35L, max_st_rank = 6L,
  n_spatial_knots = 14L, n_phenology_knots = 10L,
  partial_pooling = TRUE, spatial_smooth = TRUE, temporal_trends = TRUE,
  site_re = TRUE, use_lbfgs = TRUE, max_lbfgs = 150L, n_outer_reml = 2L,
  tol = 1e-5, ncores = ncores, verbose = FALSE
)
val_fwer <- validate_jsdm(fit_tr, sp_fl$val, train_data = sp_fl$train,
                          alpha = 0.05, control = "FWER",
                          null_mode = "train_refit", max_null_iter = 60L)
val_fdr <- val_fwer
val_fdr$adjusted <- stats::p.adjust(val_fdr$p_value, method = "BH")
val_fdr$confirmed <- val_fdr$adjusted < 0.05
val_ui_exact <- validate_jsdm(fit_tr, sp_fl$val, alpha = 0.05, control = "FWER",
                              null_mode = "refit", max_null_iter = 60L)
cat("\nSite-Split Paired Predictive Validation (train_refit, FWER <= 0.05):\n")
print(val_fwer)
cat("\nSite-Split Exact Composite-Null Universal Inference (val_refit, FWER <= 0.05):\n")
print(val_ui_exact)
flush.console()

# -----------------------------------------------------------------------------
# 3. Predict Yearly Richness & 15-Year Change Across ALL 93,135 Waterbodies
# -----------------------------------------------------------------------------
cat("\n=== Predicting across all 93,135 standing waterbodies in Flanders ===\n")
t_pred0 <- proc.time()[3]
n_all <- nrow(X_all93k)
chunk_sz <- 15000L
mean_rich_all <- numeric(n_all)
slope_rich_all <- numeric(n_all)
change_rich_all <- numeric(n_all)
rich_y1 <- numeric(n_all)
rich_yN <- numeric(n_all)
for (s0 in seq(1L, n_all, by = chunk_sz)) {
  e0 <- min(n_all, s0 + chunk_sz - 1L)
  idx <- s0:e0
  pr <- predict_richness(fit, X_new = X_all93k[idx, , drop = FALSE],
                         coords_new = coords_all93k[idx, , drop = FALSE])
  mean_rich_all[idx]   <- pr$mean_richness
  slope_rich_all[idx]  <- pr$slope_per_year
  change_rich_all[idx] <- pr$total_change
  rich_y1[idx]         <- pr$richness[, 1L]
  rich_yN[idx]         <- pr$richness[, ncol(pr$richness)]
}
t_pred <- proc.time()[3] - t_pred0
cat(sprintf("Predicted all %d waterbodies x %d years x %d species in %.2f s!\n",
            n_all, dat_full$n_years, S, t_pred))
cat(sprintf("All Flanders richness: mean=%.2f (IQR %.2f-%.2f) | 15-yr change: mean=%+.2f, min=%+.2f, q05=%+.2f, med=%+.2f, q95=%+.2f, max=%+.2f\n",
            mean(mean_rich_all), quantile(mean_rich_all, 0.25), quantile(mean_rich_all, 0.75),
            mean(change_rich_all), min(change_rich_all), quantile(change_rich_all, 0.05),
            median(change_rich_all), quantile(change_rich_all, 0.95), max(change_rich_all)))
campine_idx <- which(coords_all93k[, 1] > 180000 & coords_all93k[, 2] > 190000)
cat(sprintf("Campine NE Flanders (%d waterbodies): mean rich=%.2f | 15-yr change: mean=%+.2f, min=%+.2f, q05=%+.2f, med=%+.2f, frac loss>1=%.1f%%, frac loss>3=%.1f%%\n",
            length(campine_idx), mean(mean_rich_all[campine_idx]),
            mean(change_rich_all[campine_idx]), min(change_rich_all[campine_idx]),
            quantile(change_rich_all[campine_idx], 0.05), median(change_rich_all[campine_idx]),
            100 * mean(change_rich_all[campine_idx] < -1),
            100 * mean(change_rich_all[campine_idx] < -3)))

# -----------------------------------------------------------------------------
# 4. Detailed Species-by-Species Ecological Audit (Addressing Every Critique!)
# -----------------------------------------------------------------------------
ci_occ <- confint(fit, "occupancy", level = 0.95, type = "sandwich")
ci_det <- confint(fit, "detection", level = 0.95, type = "sandwich")
ci_tr  <- confint(fit, "traits", level = 0.95)
tr_df  <- predict_trends(fit)
tr_df$calendar_year <- yr_levels[tr_df$year]
tr_slopes <- confint(fit, "trends", level = 0.95, type = "sandwich")
det_counts <- colSums(Y)
tr_slopes$detections <- as.integer(det_counts[tr_slopes$species])
tr_slopes <- tr_slopes[order(tr_slopes$slope_per_year, decreasing = TRUE), ]

cat("\n=== AUDIT 1: Trend SEs vs Detection Counts (Point 2) ===\n")
cat(sprintf("Cor(trend SE, 1/sqrt(detections)) = %.3f\n",
            cor(tr_slopes$se, 1 / sqrt(tr_slopes$detections))))
print(tr_slopes[tr_slopes$species %in% c("Somatochlora arctica", "Orthetrum cancellatum",
                                          "Leucorrhinia rubicunda", "Sympetrum danae",
                                          "Leucorrhinia caudalis", "Ischnura elegans"),
                c("species", "detections", "slope_per_year", "se", "lower", "upper", "p_value", "significant")],
      row.names = FALSE)

cat("\n=== AUDIT 2: Leucorrhinia rubicunda Coastal & Acidophilic Specialists (Points 7 & 9) ===\n")
print(ci_occ[ci_occ$species == "Leucorrhinia rubicunda" &
             ci_occ$predictor %in% c("Coastal habitat", "Heathland", "Pine forest", "Wetland"), ],
      row.names = FALSE)

cat("\nAcidophilic specialists (Heathland & Pine forest):\n")
acido <- c("Aeshna juncea", "Sympetrum danae", "Leucorrhinia rubicunda",
           "Leucorrhinia dubia", "Coenagrion hastulatum")
print(ci_occ[ci_occ$species %in% acido & ci_occ$predictor %in% c("Heathland", "Pine forest"),
             c("species", "predictor", "estimate", "se", "lower", "upper", "p_value", "significant")],
      row.names = FALSE)

heath <- ci_occ[ci_occ$predictor == "Heathland", ]
pine  <- ci_occ[ci_occ$predictor == "Pine forest", ]
env_no_int <- ci_occ[ci_occ$predictor != "Intercept", ]
cat(sprintf("Total significant env effects (95%% CI): %d / %d\n",
            sum(env_no_int$significant), nrow(env_no_int)))
cat(sprintf("Heathland significant: +%d positive, -%d negative (out of 50 species)\n",
            sum(heath$significant & heath$estimate > 0),
            sum(heath$significant & heath$estimate < 0)))
cat(sprintf("Pine forest significant: +%d positive, -%d negative (out of 50 species)\n",
            sum(pine$significant & pine$estimate > 0),
            sum(pine$significant & pine$estimate < 0)))
cat(sprintf("Trends significant: +%d increasing, -%d declining (out of 50 species)\n",
            sum(tr_slopes$significant & tr_slopes$slope_per_year > 0),
            sum(tr_slopes$significant & tr_slopes$slope_per_year < 0)))

cat("\nTop 8 increasing species (logit/yr):\n"); print(head(tr_slopes[, 1:7], 8), row.names = FALSE)
cat("\nTop 8 declining species (logit/yr):\n"); print(tail(tr_slopes[, 1:7], 8), row.names = FALSE)
cat("\nSignificant fourth-corner trait effects (95% CI):\n")
print(ci_tr[ci_tr$significant & ci_tr$predictor != "Intercept" & ci_tr$trait != "Intercept", ], row.names = FALSE)

# Save full summary RDS + CSV tables
summary_out <- list(
  version = "0.2.0",
  n_visits = dat_full$n_visits,
  n_units = dat_full$n_units,
  n_sites_vis = dat_full$n_sites,
  n_sites_all = n_all,
  n_years = dat_full$n_years,
  years = yr_levels,
  n_observers = dat_full$n_observers,
  n_species = S,
  elapsed_fit = fit$elapsed,
  elapsed_pred93k = t_pred,
  ncores = ncores,
  loglik = fit$loglik,
  converged = fit$converged,
  lbfgs_iters = fit$lbfgs_iters,
  grad_inf = fit$grad_inf,
  k_spatial = fit$k_spatial,
  k_obs = fit$k_obs,
  k_st = fit$k_st,
  hit_spatial_cap = fit$hit_spatial_cap,
  hit_obs_cap = fit$hit_obs_cap,
  lam_spatial = fit$lam_spatial,
  spatial_edf = fit$spatial_edf,
  sigma_w = fit$sigma_w,
  spatial_signal = fit$spatial_signal,
  phylo_signal_occ = fit$phylo_signal,
  phylo_signal_det = fit$phylo_signal_det,
  rank_trace = fit$rank_trace,
  ci_occ = ci_occ,
  ci_det = ci_det,
  ci_traits = ci_tr,
  trend_slopes = tr_slopes,
  val_fwer = val_fwer,
  val_fdr = val_fdr,
  val_ui_exact = val_ui_exact,
  mean_rich_93k = mean(mean_rich_all),
  iqr_rich_93k = quantile(mean_rich_all, c(0.25, 0.75)),
  change_rich_93k = mean(change_rich_all),
  campine_change_summary = summary(change_rich_all[campine_idx])
)
saveRDS(summary_out, file.path(out_dir, "flanders_odonata_summary.rds"))
write.csv(val_fwer, file.path(out_dir, "flanders_universal_inference.csv"), row.names = FALSE)
write.csv(tr_slopes, file.path(out_dir, "flanders_species_trends.csv"), row.names = FALSE)
write.csv(ci_occ, file.path(out_dir, "flanders_env_effects.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Publication-Quality Figures (PNG 300 DPI + Vector PDF)
# -----------------------------------------------------------------------------
base_th <- theme_minimal(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.4, color = "#0F2537"),
    plot.subtitle = element_text(size = 8.2, color = "#4A5568"),
    panel.grid = element_blank()
  )

# === Figure 2: Detection Process (Phenology + Observer Ordination) ===
ph <- predict_phenology(fit, "relative")
pk <- apply(ph, 2L, which.max)
ord_ph <- order(pk)
ph_ord <- ph[, ord_ph, drop = FALSE]
df_ph <- expand.grid(week = seq_len(nrow(ph_ord)), species = colnames(ph_ord), KEEP.OUT.ATTRS = FALSE)
df_ph$intensity <- as.numeric(ph_ord)
df_ph$species <- factor(df_ph$species, levels = rev(colnames(ph_ord)))

p2A <- ggplot(df_ph, aes(x = week, y = species, fill = intensity)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Rel. activity") +
  scale_x_continuous(breaks = c(1, 13, 26, 39, 52),
                     labels = c("Jan", "Apr", "Jul", "Oct", "Dec"), expand = c(0, 0)) +
  labs(title = "A. Estimated Seasonal Phenology (50 Odonata Species)",
       subtitle = "REML cyclic B-splines across 53 weeks (ordered by peak flight week)",
       x = "Season (week of year)", y = NULL) +
  base_th + theme(axis.text.y = element_text(size = 6.2, face = "italic"),
                  legend.position = "bottom")

M_obs <- tcrossprod(fit$U_obs, fit$V_obs)
ord_o <- order(fit$U_obs[, 1L])
ord_so <- order(fit$V_obs[, 1L])
M_obs <- M_obs[ord_o, ord_so, drop = FALSE]
df_ob <- expand.grid(observer = seq_len(nrow(M_obs)), species = colnames(M_obs), KEEP.OUT.ATTRS = FALSE)
df_ob$eff <- pmax(-2.5, pmin(2.5, as.numeric(M_obs)))
df_ob$species <- factor(df_ob$species, levels = colnames(M_obs))

p2B <- ggplot(df_ob, aes(x = observer, y = species, fill = eff)) +
  geom_tile() +
  scale_fill_gradient2(low = "#C84B31", mid = "#FCFDFE", high = "#00798C",
                       midpoint = 0, limits = c(-2.5, 2.5), name = "Logit bias") +
  labs(title = sprintf("B. Observer Detection Ordination (%d Observers, k = %d%s)",
                       dat_full$n_observers, fit$k_obs, if (fit$hit_obs_cap) " [cap]" else ""),
       subtitle = "Ordered by primary observer skill / reporting-preference latent axis",
       x = "Citizen-science observer (ordered)", y = NULL) +
  base_th + theme(axis.text.y = element_text(size = 6.2, face = "italic"),
                  legend.position = "bottom")

save_pair <- function(p1, p2, fname_base, w = 12.2, h = 7.6, widths = c(1, 1)) {
  for (is_pdf in c(FALSE, TRUE)) {
    fp <- file.path(out_dir, paste0(fname_base, if (is_pdf) ".pdf" else ".png"))
    if (is_pdf) grDevices::pdf(fp, width = w, height = h) else grDevices::png(fp, width = w, height = h, units = "in", res = 300)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = grid::unit(widths, "null"))))
    print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    print(p2, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
    grDevices::dev.off()
  }
}
save_pair(p2A, p2B, "fig2_flanders_detection", w = 12.2, h = 7.6)

# === Figure 3: Environmental Effects & Residual Co-Occurrence ===
ci_env <- ci_occ[ci_occ$predictor != "Intercept", ]
ci_env$est_clip <- pmax(-3.5, pmin(3.5, ci_env$estimate))
ci_env$star <- ifelse(ci_env$significant, "*", "")
B_mat <- fit$beta[-1L, , drop = FALSE]
sp_ord_e <- colnames(B_mat)[hclust(dist(t(B_mat)))$order]
ci_env$species <- factor(ci_env$species, levels = sp_ord_e)

p3A <- ggplot(ci_env, aes(x = predictor, y = species, fill = est_clip)) +
  geom_tile() +
  geom_text(aes(label = star), size = 2.6, color = "#0F2537") +
  scale_fill_gradient2(low = "#C84B31", mid = "#FCFDFE", high = "#00798C",
                       midpoint = 0, limits = c(-3.5, 3.5), name = "Logit beta") +
  labs(title = "A. Land-Cover & Area Associations (ref: Agriculture)",
       subtitle = sprintf("* = 95%% GH + Louis + spatial-Schur sandwich CI excludes 0 (%d/600)",
                          sum(env_no_int$significant)),
       x = NULL, y = NULL) +
  base_th + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7.2),
                  axis.text.y = element_text(size = 5.8, face = "italic"),
                  legend.position = "bottom")

R_sp <- species_associations(fit, "spatial")
ord_r <- hclust(as.dist(1 - R_sp))$order
R_ord <- R_sp[ord_r, ord_r]
df_r <- expand.grid(sp1 = rownames(R_ord), sp2 = colnames(R_ord), KEEP.OUT.ATTRS = FALSE)
df_r$cor <- as.numeric(R_ord)
df_r$sp1 <- factor(df_r$sp1, levels = rownames(R_ord))
df_r$sp2 <- factor(df_r$sp2, levels = rev(colnames(R_ord)))

p3B <- ggplot(df_r, aes(x = sp1, y = sp2, fill = cor)) +
  geom_tile() +
  scale_fill_gradient2(low = "#C84B31", mid = "#FCFDFE", high = "#00798C",
                       midpoint = 0, limits = c(-1, 1), name = "Residual r") +
  labs(title = sprintf("B. Residual Co-Occurrence (k = %d, Spatial = %.0f%%, med sigma_w = %.2f)",
                       fit$k_spatial, 100 * mean(fit$spatial_signal), median(fit$sigma_w)),
       subtitle = sprintf("REML phylogenetic signal: rho_occ = %.0f%%, rho_det = %.0f%%",
                          100 * fit$phylo_signal, 100 * fit$phylo_signal_det),
       x = NULL, y = NULL) +
  base_th + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.2, face = "italic"),
                  axis.text.y = element_text(size = 5.2, face = "italic"),
                  legend.position = "bottom")

save_pair(p3A, p3B, "fig3_flanders_community", w = 13.0, h = 7.8, widths = c(0.95, 1.05))

# === Figure 4: Interannual Trends + 93,135-Waterbody Flanders Richness Maps ===
pick_sp <- c(head(tr_slopes$species, 6L), tail(tr_slopes$species, 6L))
tr_sub <- tr_df[tr_df$species %in% pick_sp, ]
tr_sub$species <- factor(tr_sub$species, levels = pick_sp)
tr_sub$Direction <- ifelse(tr_sub$species %in% head(tr_slopes$species, 6L), "Increasing", "Declining")

p4A <- ggplot(tr_sub, aes(x = calendar_year, y = occupancy, color = Direction, fill = Direction)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.22, color = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ species, scales = "free_y", ncol = 3) +
  scale_color_manual(values = c("Increasing" = "#00798C", "Declining" = "#C84B31"), name = NULL) +
  scale_fill_manual(values = c("Increasing" = "#00798C", "Declining" = "#C84B31"), name = NULL) +
  scale_x_continuous(breaks = c(min(yr_levels), round(mean(yr_levels)), max(yr_levels))) +
  labs(title = "A. Strongest 15-Year Occupancy Trends (Exact Fisher 95% CIs)",
       subtitle = "Top 6 expanding (teal) and top 6 declining (coral) Odonata (desensitized archive)",
       x = "Year", y = "Marginal occupancy probability") +
  theme_minimal(base_size = 8.5) +
  theme(plot.title = element_text(face = "bold", size = 10, color = "#0F2537"),
        plot.subtitle = element_text(size = 8, color = "#4A5568"),
        strip.text = element_text(face = "italic", size = 7.2),
        legend.position = "bottom",
        panel.grid.minor = element_blank())

map_df <- data.frame(
  X_km = coords_all93k[, 1L] / 1000,
  Y_km = coords_all93k[, 2L] / 1000,
  Richness = mean_rich_all,
  Change = pmax(-4, pmin(4, change_rich_all))
)
map_df_r <- map_df[order(map_df$Richness), ]
p4B <- ggplot(map_df_r, aes(x = X_km, y = Y_km, color = Richness)) +
  geom_point(size = 0.16, alpha = 0.72) +
  coord_equal() +
  scale_color_viridis_c(option = "viridis", name = "Species") +
  labs(title = "B. Predicted Mean Odonata Richness (93,135 Waterbodies)",
       subtitle = sprintf("GH-marginalized extrapolation in %.2f s (mean = %.1f species)",
                          t_pred, mean(mean_rich_all)),
       x = "Easting (km, Lambert 72)", y = "Northing (km)") +
  base_th + theme(legend.position = "right")

map_df_c <- map_df[order(abs(map_df$Change)), ]
p4C <- ggplot(map_df_c, aes(x = X_km, y = Y_km, color = Change)) +
  geom_point(size = 0.16, alpha = 0.72) +
  coord_equal() +
  scale_color_gradient2(low = "#C84B31", mid = "#EBF1F5", high = "#00798C",
                        midpoint = 0, limits = c(-4, 4), name = "Delta S") +
  labs(title = sprintf("C. Predicted 15-Year Richness Change (%d-%d)",
                       min(yr_levels), max(yr_levels)),
       subtitle = sprintf("Mean waterbody change = %+.2f species (Campine min = %+.2f)",
                          mean(change_rich_all), min(change_rich_all[campine_idx])),
       x = "Easting (km, Lambert 72)", y = "Northing (km)") +
  base_th + theme(legend.position = "right")

for (is_pdf in c(FALSE, TRUE)) {
  fp <- file.path(out_dir, paste0("fig4_flanders_trends_maps", if (is_pdf) ".pdf" else ".png"))
  if (is_pdf) grDevices::pdf(fp, width = 12.8, height = 7.6) else grDevices::png(fp, width = 12.8, height = 7.6, units = "in", res = 300)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2, widths = grid::unit(c(1.05, 1.0), "null"))))
  print(p4A, vp = grid::viewport(layout.pos.row = 1:2, layout.pos.col = 1))
  print(p4B, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p4C, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
  grDevices::dev.off()
}
cat("Saved fig2, fig3, fig4 PNG + PDF successfully!\n")
