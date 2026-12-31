# Constructing cyclic phenology, temporal, 2-D spatial, 3-D spatiotemporal, and phylo bases
set.seed(30)

# 1. Cyclic seasonal phenology B-spline basis (52 weeks wrapping smoothly Dec -> Jan)
cyc <- make_cyclic_basis(seq_len(52L), n_knots = 8L, range_x = c(1, 52))
c(dim_B = dim(cyc$B), wrap_diff = max(abs(cyc$B[1L, ] - cyc$B[52L, ])))

# 2. Smooth interannual temporal basis over a 10-year monitoring programme
tb <- make_temporal_basis(2015:2024, n_knots_time = 6L)
dim(tb$B)

# 3. 2-D projected spatial B-spline basis and 3-D spatiotemporal tensor-product basis
coords <- matrix(runif(80L, -1, 1), 40L, 2L)
sb <- make_spatial_basis(coords, n_knots_1d = 5L)
stb <- make_spatiotemporal_basis(coords, years = 2019:2024,
                                 n_knots_1d = 4L, n_knots_time = 4L)
c(spatial_basis_cols = ncol(sb$B), st_penalty_dim = nrow(stb$S))

# 4. Strict SPD phylogenetic correlation matrix from a matrix or ape::phylo tree
sp_names <- paste0("Odonata", seq_len(8L))
C_mat <- exp(-as.matrix(stats::dist(seq_len(8L))) / 2.5)
dimnames(C_mat) <- list(sp_names, sp_names)
C_spd <- phylo_cor_matrix(C_mat, species = sp_names)
round(C_spd[1:4, 1:4], 2)

if (requireNamespace("ape", quietly = TRUE)) {
  tr <- ape::rcoal(8L, tip.label = sp_names)
  C_tree <- phylo_cor_matrix(tr, species = sp_names)
  round(C_tree[1:4, 1:4], 2)
}
