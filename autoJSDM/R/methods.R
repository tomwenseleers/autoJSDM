#' @importFrom utils globalVariables
NULL

utils::globalVariables(c(
  "sp1", "sp2", "cor", "predictor", "species", "est_clip", "star",
  "trait", "estimate", "week", "intensity", "observer", "eff",
  "year", "occupancy", "lower", "upper"
))

#' Print, Summarise, Extract Coefficients, Predict, and Plot an autoJSDM Fit
#'
#' Standard S3 methods for \code{"autoJSDM"} objects, including publication-ready
#' \pkg{ggplot2} visualisations of residual interspecific associations,
#' environmental and fourth-corner trait effects with frequentist significance
#' stars, seasonal phenology heatmaps, observer-species detection ordinations,
#' and interannual occupancy trajectories with 95\% confidence bands.
#'
#' @param x,object A fitted \code{"autoJSDM"} object.
#' @param newdata Optional new site environmental matrix for \code{predict()}.
#' @param coords_new Optional 2-column coordinates for new sites.
#' @param type For \code{predict()}: \code{"response"} or \code{"link"}. For
#'   \code{plot()}: \code{"associations"}, \code{"effects"}, \code{"traits"},
#'   \code{"phenology"}, \code{"observer"}, or \code{"trends"}.
#' @param level Confidence level for significance stars / CI bands (default \code{0.95}).
#' @param ... Further S3 arguments.
#' @return \code{print()} and \code{summary()} return \code{x}/\code{object}
#'   invisibly; \code{coef()} returns the species coefficient matrix;
#'   \code{predict()} returns fitted/predicted values; \code{plot()} returns a
#'   \code{ggplot} object.
#' @example examples/autoJSDM_methods.R
#' @name autoJSDM_methods
#' @export
print.autoJSDM <- function(x, ...) {
  if (identical(x$mode, "occupancy")) {
    cat(sprintf("autoJSDM [Site-Occupancy Spatiotemporal JSDM] | %d visits (%d site-years) x %d species\n",
                x$n_visits, x$n_units, x$n_species))
    cat(sprintf("Sites = %d | Years = %d | Observers = %d | Criterion = %s\n",
                x$n_sites, x$n_years, x$n_observers, x$ic))
    cap_sp <- if (isTRUE(x$hit_spatial_cap)) " [hit cap]" else ""
    cap_ob <- if (isTRUE(x$hit_obs_cap)) " [hit cap]" else ""
    cat(sprintf("Selected latent ranks: spatial = %d%s | observer = %d%s | spatiotemporal = %d\n",
                x$k_spatial, cap_sp, x$k_obs, cap_ob, x$k_st))
    if (isTRUE(x$site_re) && length(x$sigma_w)) {
      cat(sprintf("Waterbody random effect SD (GH marginalized): median = %.2f (range %.2f-%.2f)\n",
                  stats::median(x$sigma_w), min(x$sigma_w), max(x$sigma_w)))
    }
    if (length(x$spatial_signal)) {
      cat(sprintf("Mean spatial signal fraction = %.1f%%\n", 100 * mean(x$spatial_signal)))
    }
    if (is.finite(x$phylo_signal)) {
      cat(sprintf("REML phylogenetic signal (occupancy) = %.1f%%\n", 100 * x$phylo_signal))
    }
    conv_str <- if (isTRUE(x$converged)) sprintf("converged (%d L-BFGS iters, |g|_inf=%.2e)", x$lbfgs_iters, x$grad_inf)
      else sprintf("NOT converged (%d L-BFGS iters, |g|_inf=%.2e)", x$lbfgs_iters, x$grad_inf)
    cat(sprintf("Exact marginalized log-likelihood = %.2f | %s | Elapsed = %.2f s (%d threads)\n",
                x$loglik, conv_str, x$elapsed, x$ncores))
  } else {
    cat(sprintf("autoJSDM [Standard JSDM: %s / %s] | %d sites x %d species\n",
                x$family$name, x$family$link, x$n_sites, x$n_species))
    cat(sprintf("Selected latent rank = %d | Criterion = %s | Covariates = %d\n",
                x$k, x$ic, nrow(x$beta)))
    if (length(x$spatial_signal)) {
      cat(sprintf("Mean spatial signal fraction = %.1f%%\n", 100 * mean(x$spatial_signal)))
    }
    if (is.finite(x$phylo_signal)) {
      cat(sprintf("REML phylogenetic signal = %.1f%%\n", 100 * x$phylo_signal))
    }
    cat(sprintf("Log-likelihood = %.2f | Elapsed = %.2f s (%d threads)\n",
                x$loglik, x$elapsed, x$ncores))
  }
  invisible(x)
}

#' @rdname autoJSDM_methods
#' @export
summary.autoJSDM <- function(object, level = 0.95, ...) {
  print.autoJSDM(object)
  ci <- confint.autoJSDM(object, parm = "occupancy", level = level)
  ci_no_int <- ci[ci$predictor != "Intercept", , drop = FALSE]
  if (nrow(ci_no_int) > 0L) {
    cat(sprintf("\nEnvironmental associations (%d/%d significant at %.0f%% CI):\n",
                sum(ci_no_int$significant), nrow(ci_no_int), 100 * level))
    tab <- stats::aggregate(significant ~ predictor, ci_no_int, sum)
    names(tab)[2L] <- "n_sig_species"
    print(tab, row.names = FALSE)
  }
  if (!is.null(object$G)) {
    cat("\nFourth-corner trait-environment matrix G:\n")
    print(round(object$G, 3))
  }
  invisible(object)
}

#' @rdname autoJSDM_methods
#' @export
coef.autoJSDM <- function(object, ...) {
  if (identical(object$mode, "occupancy")) {
    return(list(occupancy = object$beta, detection = object$beta_det, traits = object$G))
  }
  object$beta
}

#' @rdname autoJSDM_methods
#' @export
predict.autoJSDM <- function(object, newdata = NULL, coords_new = NULL,
                             type = c("response", "link"), ...) {
  type <- match.arg(type)
  predict_occupancy(object, X_new = newdata, coords_new = coords_new, type = type)
}

#' @rdname autoJSDM_methods
#' @export
plot.autoJSDM <- function(x, type = c("associations", "effects", "traits",
                                      "phenology", "observer", "trends"),
                          level = 0.95, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plot.autoJSDM().")
  }
  type <- match.arg(type)
  base_th <- ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", color = "#0F2537"),
                   panel.grid = ggplot2::element_blank())

  if (type == "associations") {
    R <- species_associations(x, "spatial")
    ord <- if (ncol(R) >= 3L) stats::hclust(stats::as.dist(1 - R))$order else seq_len(ncol(R))
    R <- R[ord, ord, drop = FALSE]
    df <- expand.grid(sp1 = rownames(R), sp2 = colnames(R), KEEP.OUT.ATTRS = FALSE)
    df$cor <- as.numeric(R)
    df$sp1 <- factor(df$sp1, levels = rownames(R))
    df$sp2 <- factor(df$sp2, levels = rev(colnames(R)))
    return(ggplot2::ggplot(df, ggplot2::aes(x = sp1, y = sp2, fill = cor)) +
             ggplot2::geom_tile() +
             ggplot2::scale_fill_gradient2(low = "#C84B31", mid = "#FCFDFE", high = "#00798C",
                                           midpoint = 0, limits = c(-1, 1), name = "r") +
             ggplot2::labs(title = "Residual Interspecific Co-Occurrence Matrix", x = NULL, y = NULL) +
             base_th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
                                      axis.text.y = ggplot2::element_text(size = 7)))
  }

  if (type == "effects") {
    ci <- confint.autoJSDM(x, "occupancy", level = level)
    ci$est_clip <- pmax(-4, pmin(4, ci$estimate))
    ci$star <- ifelse(ci$significant, "*", "")
    return(ggplot2::ggplot(ci, ggplot2::aes(x = predictor, y = species, fill = est_clip)) +
             ggplot2::geom_tile() +
             ggplot2::geom_text(ggplot2::aes(label = star), size = 3.2, color = "#0F2537") +
             ggplot2::scale_fill_gradient2(low = "#C84B31", mid = "#FCFDFE", high = "#00798C",
                                           midpoint = 0, name = "Beta") +
             ggplot2::labs(title = "Environmental Associations (* = 95% Frequentist CI excludes 0)",
                           x = NULL, y = NULL) +
             base_th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                                      axis.text.y = ggplot2::element_text(size = 7)))
  }

  if (type == "traits") {
    ci <- confint.autoJSDM(x, "traits", level = level)
    ci$star <- ifelse(ci$significant, "*", "")
    return(ggplot2::ggplot(ci, ggplot2::aes(x = predictor, y = trait, fill = estimate)) +
             ggplot2::geom_tile() +
             ggplot2::geom_text(ggplot2::aes(label = star), size = 4, color = "#0F2537") +
             ggplot2::scale_fill_gradient2(low = "#C84B31", mid = "#FCFDFE", high = "#00798C",
                                           midpoint = 0, name = "G") +
             ggplot2::labs(title = "Fourth-Corner Trait-Environment Effects", x = NULL, y = NULL) +
             base_th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  }

  if (type == "phenology") {
    ph <- predict_phenology(x, "relative")
    pk <- apply(ph, 2L, which.max)
    ord <- order(pk)
    ph <- ph[, ord, drop = FALSE]
    df <- expand.grid(week = seq_len(nrow(ph)), species = colnames(ph), KEEP.OUT.ATTRS = FALSE)
    df$intensity <- as.numeric(ph)
    df$species <- factor(df$species, levels = rev(colnames(ph)))
    return(ggplot2::ggplot(df, ggplot2::aes(x = week, y = species, fill = intensity)) +
             ggplot2::geom_tile() +
             ggplot2::scale_fill_viridis_c(option = "magma", direction = -1, name = "Rel. activity") +
             ggplot2::labs(title = "Estimated Seasonal Phenology", x = "Week", y = NULL) +
             base_th + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7)))
  }

  if (type == "observer") {
    if (is.null(x$U_obs) || ncol(x$U_obs) == 0L) stop("No observer latent factors were selected.")
    M <- tcrossprod(x$U_obs, x$V_obs)
    ord_o <- order(x$U_obs[, 1L]); ord_s <- order(x$V_obs[, 1L])
    M <- M[ord_o, ord_s, drop = FALSE]
    df <- expand.grid(observer = seq_len(nrow(M)), species = colnames(M), KEEP.OUT.ATTRS = FALSE)
    df$eff <- pmax(-2.5, pmin(2.5, as.numeric(M)))
    df$species <- factor(df$species, levels = colnames(M))
    return(ggplot2::ggplot(df, ggplot2::aes(x = observer, y = species, fill = eff)) +
             ggplot2::geom_tile() +
             ggplot2::scale_fill_gradient2(low = "#C84B31", mid = "#FCFDFE", high = "#00798C",
                                           midpoint = 0, name = "Logit") +
             ggplot2::labs(title = "Observer-Specific Detection Ordination", x = "Observer (ordered)", y = NULL) +
             base_th + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7)))
  }

  # trends
  tr <- predict_trends(x, level = level)
  ggplot2::ggplot(tr, ggplot2::aes(x = year, y = occupancy)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "#00798C", alpha = 0.22) +
    ggplot2::geom_line(color = "#0F2537", linewidth = 0.7) +
    ggplot2::facet_wrap(~ species, scales = "free_y") +
    ggplot2::labs(title = "Interannual Occupancy Trends (95% Frequentist CIs)",
                  x = "Year", y = "Mean occupancy probability") +
    ggplot2::theme_minimal(base_size = 9)
}

#' @keywords internal
#' @example examples/autoJSDM-package.R
"_PACKAGE"
